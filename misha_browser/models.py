"""ML model checkpoint loading, adapter introspection, and in-silico edit helpers.

Integrates ``pymisha >= 0.31.0`` model virtual tracks (``pm.gvtrack_create(name, model, head=...)``)
and ``pymisha_nn`` adapters (``CutHeadV4Runner``, ``CherimoyaRunner``, ``GenericPyTorchRunner``)
while remaining completely optional when ``torch`` or ``pymisha_nn`` is not installed.
"""

from __future__ import annotations

import hashlib
import importlib
import importlib.util
import inspect
import logging
import math
import os
import re
import sys
import warnings
from pathlib import Path
from typing import Any

import numpy as np
import pandas as pd
import pymisha as pm


log = logging.getLogger(__name__)

DEFAULT_MODEL_BATCH_SIZE = 32
DEFAULT_MAX_MODEL_WINDOWS = 128
DEFAULT_MAX_2D_WINDOWS = 32
MAX_2D_POS_BINS = 1000
MAX_EDIT_SPAN_BP = 50_000
MAX_EDIT_OPS = 64

_OHE_LUT = np.zeros((128, 4), dtype=np.float32)
_OHE_LUT[ord("A")] = _OHE_LUT[ord("a")] = (1.0, 0.0, 0.0, 0.0)
_OHE_LUT[ord("C")] = _OHE_LUT[ord("c")] = (0.0, 1.0, 0.0, 0.0)
_OHE_LUT[ord("G")] = _OHE_LUT[ord("g")] = (0.0, 0.0, 1.0, 0.0)
_OHE_LUT[ord("T")] = _OHE_LUT[ord("t")] = (0.0, 0.0, 0.0, 1.0)
_CODE_OHE_LUT = np.array(
    [
        [1.0, 0.0, 0.0, 0.0],
        [0.0, 1.0, 0.0, 0.0],
        [0.0, 0.0, 1.0, 0.0],
        [0.0, 0.0, 0.0, 1.0],
        [0.0, 0.0, 0.0, 0.0],
    ],
    dtype=np.float32,
)

def _checkout_root() -> Path:
    """Root of this checkout; a linked git worktree maps back to its main checkout."""
    root = Path(__file__).resolve().parents[1]
    dot_git = root / ".git"
    try:
        if dot_git.is_file():
            # "gitdir: <main>/.git/worktrees/<name>"
            gitdir = Path(dot_git.read_text(encoding="utf-8").partition("gitdir:")[2].strip())
            if gitdir.parent.name == "worktrees" and gitdir.parent.parent.name == ".git":
                return gitdir.parents[2]
    except OSError:
        pass
    return root


# Default search locations are relative to this checkout, which sits next to its sibling
# libraries (.../<lab user>/VOVA_MODULES/{mishadb-browser,pymisha_nn,pyvplot}).
_MODULES_DIR = _checkout_root().parent
_LAB_USER_DIR = _MODULES_DIR.parent
_DEFAULT_PYMISHA_NN_DIRS = (
    str(_MODULES_DIR / "pymisha_nn"),
    str(_LAB_USER_DIR / "projects" / "pymisha_nn"),
)
# Legacy absolute lab paths (WEXAC + mounted macOS volume), consulted last: the vplot2d /
# cuthead_v4 sources are not part of the sibling-module layout.
_LEGACY_LAB_DEFAULT_CUTHEAD_DIRS = (
    "/home/labs/barkailab/vovam/KLF_paper_analysis/cherimoya_trial/vplot2d",
    "/Volumes/barkailab/vovam/KLF_paper_analysis/cherimoya_trial/vplot2d",
)
_DEFAULT_CUTHEAD_PKG_DIRS = _LEGACY_LAB_DEFAULT_CUTHEAD_DIRS
_DEFAULT_ALPHAGENOME_WEIGHTS = (
    str(
        _LAB_USER_DIR
        / "projects/skeleton_mpra_alphagenome/weights/alphagenome_pytorch/model_all_folds.safetensors"
    ),
)

# Value-source aggregators accepted by pymisha model virtual tracks.
MODEL_VTRACK_FUNCS = ("avg", "max", "min", "sum", "stddev", "lse", "first", "last")

# Static metadata for CutHeadV4 heads:
# head -> (group, dna_only, scalar, bias_centered, description)
CUTHEAD_HEAD_CATALOG: list[tuple[str, str, bool, bool, bool, str]] = [
    # Predicted 1D cleavage profiles (expected fragment-end counts per bp)
    ("cuts_1d", "profile", False, False, True, "Predicted 1D expected total cuts/bp: expm1(log1p_count) * (prob_left + prob_right)"),
    ("cuts_left", "profile", False, False, True, "Predicted 1D expected left cut-ends/bp: expm1(log1p_count) * prob_left"),
    ("cuts_right", "profile", False, False, True, "Predicted 1D expected right cut-ends/bp: expm1(log1p_count) * prob_right"),
    # Core biophysical (backbone)
    ("G", "biophysical", False, False, False, "Effective tethered generator field O * G_local"),
    ("O", "biophysical", False, False, False, "Smooth chromatin openness (backbone)"),
    ("P_motif", "biophysical", False, False, False, "Openness-gated TF motif protection"),
    ("P", "biophysical", False, False, False, "Total protection 1 - (1 - P_motif)(1 - P_nuc)"),
    ("P_nuc", "biophysical", False, False, False, "Nucleosome protection"),
    ("h_nuc", "biophysical", False, False, False, "Unbounded nucleosome steric hazard"),
    ("h_P", "biophysical", False, False, False, "Openness-gated motif steric hazard"),
    ("A", "biophysical", False, False, False, "Local MNase cleavage activity"),
    ("E", "biophysical", False, False, False, "Exposure 1 - P"),
    ("lam_int", "biophysical", False, False, True, "Effective cut intensity A * E * beta_mid"),
    ("prob_left", "biophysical", False, False, True, "Marginal 1D left fragment-end probability"),
    ("prob_right", "biophysical", False, False, True, "Marginal 1D right fragment-end probability"),
    # v0.7.0 multiscale DNA-only fast heads (gauge-invariant tilde + raw drives)
    ("G_tether_tilde", "multiscale", True, False, False, "Gauge-invariant tethered drive (EqBp/bp, DNA-only fast)"),
    ("G_pil_tilde", "multiscale", True, False, False, "Gauge-invariant pillar drive (EqBp/bp, DNA-only fast)"),
    ("G_18_tilde", "multiscale", True, False, False, "Gauge-invariant 18-bp drive (EqBp/bp, DNA-only fast)"),
    ("G_55_tilde", "multiscale", True, False, False, "Gauge-invariant 55-bp drive (EqBp/bp, DNA-only fast)"),
    ("G_total_tilde", "multiscale", True, False, False, "Gauge-invariant total drive (EqBp/bp, DNA-only fast)"),
    ("G_eff_tilde", "multiscale", True, False, False, "Gauge-invariant effective drive (EqBp/bp, DNA-only fast)"),
    ("G_tether", "multiscale", True, False, False, "Multiscale tethered drive G_pil + G_18 (DNA-only fast)"),
    ("G_pil", "multiscale", True, False, False, "Multiscale pillar drive (DNA-only fast)"),
    ("G_18", "multiscale", True, False, False, "Multiscale 18-bp drive (DNA-only fast)"),
    ("G_55", "multiscale", True, False, False, "Multiscale 55-bp drive (DNA-only fast)"),
    ("G_total", "multiscale", True, False, False, "Multiscale total drive (DNA-only fast)"),
    ("G_eff", "multiscale", True, False, False, "Multiscale effective drive (DNA-only fast)"),
    ("G_reg_local", "multiscale", True, False, False, "L1-weighted local drive (DNA-only fast)"),
    ("p_plus_pil", "multiscale", True, False, False, "Plus-strand pillar probability (DNA-only fast)"),
    # Local DNA-only fast heads
    ("G_tilde", "dna_fast", True, False, False, "Gauge-invariant generator ratio EqBp/bp (DNA-only fast)"),
    ("G_local", "dna_fast", True, False, False, "Direct DNA generator affinity (DNA-only fast)"),
    ("u_P", "dna_fast", True, False, False, "Intrinsic DNA steric protection (DNA-only fast)"),
    ("log_beta_L_raw", "dna_fast", True, False, False, "Uncentered left MNase bias (DNA-only fast)"),
    ("log_beta_R_raw", "dna_fast", True, False, False, "Uncentered right MNase bias (DNA-only fast)"),
    ("log_beta_L", "dna_fast", True, False, True, "Centered left MNase bias (DNA-only fast)"),
    ("log_beta_R", "dna_fast", True, False, True, "Centered right MNase bias (DNA-only fast)"),
    # Motif bank heads (DNA-only fast)
    ("occ_dna_max", "bank", True, False, False, "Max motif-bank occupancy across filters (DNA-only fast)"),
    ("occ_dna_sum", "bank", True, False, False, "Sum motif-bank occupancy across filters (DNA-only fast)"),
    # Scalar window heads
    ("log1p_count", "scalar", False, True, False, "Predicted log(1 + total fragments) in ±500 bp"),
    ("log_phys_rate", "scalar", False, True, True, "Predicted log total 2D physics rate"),
]

CHERIMOYA_HEAD_CATALOG: list[tuple[str, str, bool, bool, bool, str]] = [
    ("profile_counts", "profile", False, False, False, "Predicted 1 bp expected counts: prob * expm1(count)"),
    ("profile_prob", "profile", False, False, False, "Predicted 1 bp softmax profile probability"),
    ("profile", "profile", False, False, False, "Raw 1 bp profile logits"),
    ("count", "scalar", False, True, False, "Predicted scalar log-count per 1000 bp window"),
]

_MULTISCALE_ONLY = {
    "G_pil", "G_18", "G_55", "G_tether", "G_total", "G_eff", "G_reg_local",
    "G_pil_tilde", "G_18_tilde", "G_55_tilde", "G_tether_tilde", "G_total_tilde", "G_eff_tilde",
}
_BANK_ONLY = {"occ_dna_max", "occ_dna_sum"}

_ALIAS_RE = re.compile(r"^[A-Za-z][A-Za-z0-9_]*$")
_VTRACK_RE = re.compile(r"^[A-Za-z_][A-Za-z0-9_]*(?:\.[A-Za-z0-9_]+)*$")


def sanitize_alias(raw: str, fallback: str = "model") -> str:
    """Turn a filename / run name into a valid pymisha vtrack prefix."""
    s = re.sub(r"[^A-Za-z0-9_]+", "_", str(raw or "").strip()).strip("_")
    if not s:
        s = fallback
    if not s[0].isalpha():
        s = f"m_{s}"
    if s.startswith("_mb_"):
        s = f"m{s}"
    return s


def default_model_vtrack_name(alias: str, head: str, edit_id: str | None = None) -> str:
    """Build a valid pymisha vtrack identifier for (alias, head[, edit_id])."""
    clean_head = re.sub(r"[^A-Za-z0-9_]+", "_", str(head).replace(":", "_")).strip("_") or "head"
    base = f"{sanitize_alias(alias)}_{clean_head}"
    if edit_id:
        clean_ed = re.sub(r"[^A-Za-z0-9_]+", "_", str(edit_id)).strip("_") or "edit"
        base = f"{base}__{clean_ed}"
    return base


def pymisha_supports_models() -> bool:
    """Return True if the installed pymisha supports model virtual tracks (>=0.31.0)."""
    try:
        sig = inspect.signature(pm.gvtrack_create)
        return "head" in sig.parameters and "edits" in sig.parameters
    except Exception:
        return False


def _probe_torch() -> tuple[bool, str | None, list[str]]:
    try:
        import torch

        devs = ["cpu"]
        if torch.cuda.is_available():
            devs.insert(0, "cuda")
        if hasattr(torch.backends, "mps") and torch.backends.mps.is_available():
            insert_at = 1 if "cuda" in devs else 0
            devs.insert(insert_at, "mps")
        return True, str(getattr(torch, "__version__", "")), devs
    except Exception:
        return False, None, []


def resolve_device(requested: str | None = "auto") -> str:
    """Resolve 'auto' | 'cuda' | 'mps' | 'cpu' to an available torch device."""
    req = (requested or "auto").strip().lower()
    resolved = _pick_device(req)
    if req != "auto" and resolved != req:
        msg = f"Requested torch device '{req}' is not available; using '{resolved}' instead."
        warnings.warn(msg, RuntimeWarning, stacklevel=2)
    return resolved


def _pick_device(req: str) -> str:
    has_torch, _, avail = _probe_torch()
    if not has_torch:
        return "cpu"
    if req == "auto":
        return avail[0] if avail else "cpu"
    if req.startswith("cuda"):
        return req if "cuda" in avail else ("mps" if "mps" in avail else "cpu")
    if req == "mps":
        return "mps" if "mps" in avail else "cpu"
    return req


def resolve_amp_dtype(requested: str | None, device: str) -> str | None:
    """Resolve AMP precision safely for the active device (CUDA bf16/fp16; None on CPU/MPS)."""
    if requested is None:
        return None
    req = str(requested).strip().lower()
    if req in ("", "none", "off", "false", "fp32", "float32"):
        return None
    if not str(device).startswith("cuda"):
        return None
    if req == "auto":
        try:
            import torch

            return "bf16" if torch.cuda.is_bf16_supported() else "fp16"
        except Exception:
            return None
    if req in ("bf16", "bfloat16"):
        return "bf16"
    if req in ("fp16", "float16", "half"):
        return "fp16"
    raise ValueError(f"Unsupported amp_dtype {requested!r}; use 'auto', 'bf16', 'fp16', or 'none'.")


def resolve_pymisha_nn_dir(explicit: str | None = None) -> str | None:
    """Locate a local pymisha_nn checkout if not already installed as a site package."""
    cands = [explicit, os.environ.get("PYMISHA_NN_DIR"), *_DEFAULT_PYMISHA_NN_DIRS]
    for c in cands:
        if c and os.path.isdir(os.path.join(c, "pymisha_nn")):
            return os.path.abspath(c)
    return None


def resolve_cuthead_pkg_dir(explicit: str | None = None) -> str | None:
    """Locate the vplot2d / cuthead_v4 source directory across WEXAC and macOS mounts."""
    cands = [explicit, os.environ.get("CUTHEAD_PKG_DIR"), *_DEFAULT_CUTHEAD_PKG_DIRS]
    for c in cands:
        if c and os.path.isdir(c):
            return os.path.abspath(c)
    return None


def resolve_default_alphagenome_weights() -> str | None:
    """Locate default AlphaGenome PyTorch weights on WEXAC or mounted macOS volumes."""
    cands = [os.environ.get("ALPHAGENOME_WEIGHTS"), *_DEFAULT_ALPHAGENOME_WEIGHTS]
    for c in cands:
        if c and os.path.isfile(c):
            return os.path.abspath(c)
    return None


def infer_organism_from_genome(
    genome_name: str | None = None,
    chrom_sizes: dict[str, int] | None = None,
) -> str:
    """Infer 'mouse' or 'human' from the connected Misha DB genome name / chromosome sizes."""
    g = str(genome_name or "").strip().lower()
    if any(tok in g for tok in ("mm10", "mm39", "mm9", "mouse", "mus")):
        return "mouse"
    if any(tok in g for tok in ("hg38", "hg19", "grch38", "grch37", "human", "homo")):
        return "human"
    if chrom_sizes:
        c1 = chrom_sizes.get("chr1") or chrom_sizes.get("1")
        if isinstance(c1, (int, np.integer)) and int(c1) > 220_000_000:
            return "human"
    return "mouse"


def default_alphagenome_max_windows(in_window: int) -> int:
    """Safe per-model viewport window cap for AlphaGenome so wide zoom-outs stay snappy."""
    w = int(in_window)
    if w >= 524_288:
        return 4
    if w >= 131_072:
        return 8
    if w >= 32_768:
        return 16
    return 32


def import_pymisha_nn(pymisha_nn_dir: str | None = None) -> Any:
    """Import ``pymisha_nn``, adding an optional or known local checkout to ``sys.path``."""
    try:
        import pymisha_nn as pmnn

        return pmnn
    except ImportError:
        loc = resolve_pymisha_nn_dir(pymisha_nn_dir)
        if loc and loc not in sys.path:
            sys.path.insert(0, loc)
        try:
            import pymisha_nn as pmnn

            return pmnn
        except ImportError as exc:
            raise ImportError(
                "pymisha_nn (and PyTorch) is required to load CutHeadV4 or Cherimoya checkpoints. "
                "Install it with `pip install -e /path/to/pymisha_nn` or pass `--pymisha-nn-dir /path/to/pymisha_nn`."
            ) from exc


# Process-lifetime cache of the expensive, static part of get_ml_capabilities().
_ML_STATIC_CACHE: dict[tuple[Any, ...], dict[str, Any]] = {}


def _static_ml_capabilities(pymisha_nn_dir: str | None, cuthead_pkg_dir: str | None) -> dict[str, Any]:
    """Probe torch, adapters and search dirs once per distinct search-dir configuration."""
    key = (
        pymisha_nn_dir,
        cuthead_pkg_dir,
        os.environ.get("PYMISHA_NN_DIR"),
        os.environ.get("CUTHEAD_PKG_DIR"),
        os.environ.get("ALPHAGENOME_WEIGHTS"),
    )
    cached = _ML_STATIC_CACHE.get(key)
    if cached is not None:
        return cached

    has_torch, torch_ver, avail_devs = _probe_torch()
    has_pmnn = False
    pmnn_ver: str | None = None
    if has_torch:
        try:
            pmnn = import_pymisha_nn(pymisha_nn_dir)
            has_pmnn = True
            pmnn_ver = str(getattr(pmnn, "__version__", ""))
        except Exception:
            has_pmnn = False
    has_ag = bool(has_torch and has_pmnn and importlib.util.find_spec("alphagenome_pytorch") is not None)
    info = {
        "pymisha_version": str(getattr(pm, "__version__", "")),
        "supports_model_vtracks": pymisha_supports_models(),
        "has_torch": has_torch,
        "torch_version": torch_ver,
        "available_devices": avail_devs,
        "default_device": resolve_device("auto") if has_torch else "cpu",
        "has_pymisha_nn": has_pmnn,
        "pymisha_nn_version": pmnn_ver,
        "pymisha_nn_dir": resolve_pymisha_nn_dir(pymisha_nn_dir),
        "cuthead_pkg_dir": resolve_cuthead_pkg_dir(cuthead_pkg_dir),
        "has_alphagenome": has_ag,
        "default_alphagenome_weights": resolve_default_alphagenome_weights(),
    }
    _ML_STATIC_CACHE[key] = info
    return info


def get_ml_capabilities(
    *,
    pymisha_nn_dir: str | None = None,
    cuthead_pkg_dir: str | None = None,
    allow_runtime_load: bool = True,
    models_root: str | None = None,
    max_model_windows: int = DEFAULT_MAX_MODEL_WINDOWS,
    default_batch_size: int = DEFAULT_MODEL_BATCH_SIZE,
    genome_name: str | None = None,
    chrom_sizes: dict[str, int] | None = None,
) -> dict[str, Any]:
    """Inspect ML / pymisha_nn availability for /api/meta and UI hints."""
    static = _static_ml_capabilities(pymisha_nn_dir, cuthead_pkg_dir)
    return {
        **static,
        "available_devices": list(static["available_devices"]),
        "default_alphagenome_organism": infer_organism_from_genome(genome_name, chrom_sizes),
        "allow_runtime_load": bool(allow_runtime_load),
        "models_root": models_root,
        "max_model_windows": int(max_model_windows),
        "default_batch_size": int(default_batch_size),
    }


def validate_checkpoint_path(
    raw_path: str | Path,
    *,
    allow_runtime_load: bool = True,
    models_root: Path | None = None,
    from_cli: bool = False,
) -> Path:
    """Validate and resolve a checkpoint or run directory path."""
    if not from_cli and not allow_runtime_load:
        raise PermissionError(
            "Runtime checkpoint loading is disabled on non-loopback servers. "
            "Pass checkpoints via CLI flags (--cuthead / --cherimoya / --cuthead-runs) "
            "or launch with --allow-model-load / --models-root."
        )
    if not raw_path or not str(raw_path).strip():
        raise ValueError("Checkpoint path cannot be empty.")
    p = Path(str(raw_path).strip()).expanduser().resolve()
    if not from_cli and models_root is not None:
        root_res = models_root.expanduser().resolve()
        try:
            p.relative_to(root_res)
        except ValueError as exc:
            raise PermissionError(
                f"Checkpoint path '{p}' is outside the configured --models-root '{root_res}'."
            ) from exc
    if not p.exists():
        raise FileNotFoundError(f"Checkpoint or run directory not found: {p}")
    return p


def estimate_model_windows(
    span_bp: int,
    out_span: int,
    stride: int,
    sshift: int = 0,
    eshift: int = 0,
) -> int:
    """Upper-bound number of model windows needed by pymisha's plan_grid."""
    eff_span = max(1, int(span_bp) + max(0, int(eshift)) + max(0, -int(sshift)))
    st = max(1, int(stride))
    os_bp = max(1, int(out_span))
    return max(1, math.ceil((eff_span + os_bp - 1) / st))


def max_span_for_windows(max_windows: int, out_span: int, stride: int) -> int:
    """Largest viewport span (bp) guaranteed to stay within max_windows."""
    st = max(1, int(stride))
    os_bp = max(1, int(out_span))
    mw = max(1, int(max_windows))
    return max(1, mw * st - os_bp + 1)


def inspect_cuthead_heads(runner: Any) -> list[dict[str, Any]]:
    """Build static head descriptors for a loaded CutHeadV4Runner without running inference."""
    has_bank = bool(getattr(runner, "_has_bank", False))
    k_filters = int(getattr(runner, "_K", 0)) if has_bank else 0
    is_multiscale = bool(getattr(runner, "_is_multiscale", False))
    has_pillar_strand = bool(getattr(runner, "_has_pillar_strand", False))
    req_bc = bool(getattr(runner, "_requires_bias_center", False))

    heads: list[dict[str, Any]] = []
    for name, group, dna_only, scalar, bias_centered, desc in CUTHEAD_HEAD_CATALOG:
        if name in _MULTISCALE_ONLY and not is_multiscale:
            continue
        if name == "p_plus_pil" and not has_pillar_strand:
            continue
        if name in _BANK_ONLY and not has_bank:
            continue
        disabled_reason = (
            "Legacy batch-centered checkpoint: reload with a calibrated bias_center float to enable."
            if (bias_centered and req_bc)
            else None
        )
        heads.append(
            {
                "name": name,
                "group": group,
                "dna_only": dna_only,
                "scalar": scalar,
                "bias_centered": bias_centered,
                "disabled_reason": disabled_reason,
                "description": desc,
            }
        )

    if has_bank and k_filters > 0:
        for k in range(k_filters):
            heads.append(
                {
                    "name": f"occ_dna:{k}",
                    "group": "bank",
                    "dna_only": True,
                    "scalar": False,
                    "bias_centered": False,
                    "disabled_reason": None,
                    "description": f"Motif-bank filter {k} binding occupancy (DNA-only fast)",
                }
            )
    return heads


def inspect_cherimoya_heads(runner: Any) -> list[dict[str, Any]]:
    """Build static head descriptors for a loaded CherimoyaRunner."""
    return [
        {
            "name": name,
            "group": group,
            "dna_only": dna_only,
            "scalar": scalar,
            "bias_centered": bias_centered,
            "disabled_reason": None,
            "description": desc,
        }
        for name, group, dna_only, scalar, bias_centered, desc in CHERIMOYA_HEAD_CATALOG
    ]


def inspect_alphagenome_heads(runner: Any) -> list[dict[str, Any]]:
    """Build static head descriptors from an AlphaGenomeRunner catalog."""
    res = int(getattr(runner, "resolution", getattr(runner, "bin_size", 1)))
    heads: list[dict[str, Any]] = []
    for item in getattr(runner, "catalog", []) or []:
        mod = str(item.get("modality") or item.get("group") or "dnase")
        grp = str(item.get("group") or mod)
        is_1bp_only = mod in ("splice_sites", "splice_site_usage")
        disabled_reason = (
            "Requires 1 bp resolution (switch AlphaGenome resolution to 1 bp)."
            if (res == 128 and is_1bp_only)
            else None
        )
        search_parts = [
            item.get("name", ""),
            item.get("label", ""),
            item.get("biosample_name", ""),
            item.get("histone_mark", ""),
            item.get("transcription_factor", ""),
            item.get("gtex_tissue", ""),
            item.get("ontology_curie", ""),
            item.get("track_name", ""),
            mod,
        ]
        heads.append(
            {
                "name": str(item["name"]),
                "label": str(item.get("label") or item["name"]),
                "group": grp,
                "modality": mod,
                "strand": str(item.get("strand") or "."),
                "native_resolution": int(item.get("native_resolution", 1)),
                "dna_only": False,
                "scalar": False,
                "bias_centered": False,
                "disabled_reason": disabled_reason,
                "description": str(item.get("description") or item.get("label") or item["name"]),
                "search": " ".join(str(p) for p in search_parts if p).lower(),
            }
        )
    return heads


def inspect_alphagenome_hic_heads(runner: Any) -> list[dict[str, Any]]:
    """Build lightweight 2D Hi-C / Micro-C contact-map head descriptors from an AlphaGenomeRunner."""
    out: list[dict[str, Any]] = []
    for item in getattr(runner, "contact_maps_catalog", []) or []:
        search_parts = [
            item.get("name", ""),
            item.get("label", ""),
            item.get("biosample_name", ""),
            item.get("assay_title", ""),
            item.get("ontology_curie", ""),
            item.get("track_name", ""),
            "contact_maps",
            "hic",
            "micro-c",
        ]
        out.append(
            {
                "name": str(item["name"]),
                "label": str(item.get("label") or item["name"]),
                "biosample_name": str(item.get("biosample_name") or ""),
                "assay_title": str(item.get("assay_title") or ""),
                "ontology_curie": str(item.get("ontology_curie") or ""),
                "native_resolution": int(item.get("native_resolution", 2048)),
                "is_aggregate": bool(item.get("is_aggregate", False)),
                "description": str(item.get("description") or item.get("label") or item["name"]),
                "search": " ".join(str(p) for p in search_parts if p).lower(),
            }
        )
    return out


def inspect_generic_heads(model_obj: Any) -> list[dict[str, Any]]:
    """Build head descriptors for a GenericPyTorchRunner or raw pymisha model object."""
    names = [str(h) for h in getattr(model_obj, "track_names", []) or []]
    return [
        {
            "name": h,
            "group": "profile",
            "dna_only": False,
            "scalar": False,
            "bias_centered": False,
            "disabled_reason": None,
            "description": f"Model output head '{h}'",
        }
        for h in names
    ]


def recommended_heads_for(record: dict[str, Any]) -> list[str]:
    """Return sensible starter heads for one-click plotting."""
    avail = {h["name"] for h in record["heads"] if not h.get("disabled_reason")}
    adapter = record["adapter"]
    if adapter == "cuthead":
        if record.get("is_multiscale"):
            want = ["cuts_1d", "G_tether_tilde", "G_pil_tilde", "G_18_tilde", "G_55_tilde", "O", "P_motif", "log1p_count"]
        else:
            want = ["cuts_1d", "G", "G_tilde", "O", "P_motif", "A", "log1p_count"]
        picked = [h for h in want if h in avail]
        return picked or [h["name"] for h in record["heads"][:4] if not h.get("disabled_reason")]
    if adapter == "cherimoya":
        return [h for h in ("profile_counts", "count") if h in avail]
    if adapter == "alphagenome":
        runner = record.get("runner")
        rec_h = [h for h in (getattr(runner, "recommended_heads", None) or []) if h in avail]
        return rec_h or [h["name"] for h in record["heads"][:4] if not h.get("disabled_reason")]
    return [h["name"] for h in record["heads"][:6] if not h.get("disabled_reason")]


def _probe_out_window(model_obj: Any) -> int:
    """Determine output bin count per window for any pymisha model source."""
    ow = getattr(model_obj, "out_window", None)
    if isinstance(ow, (int, np.integer)) and int(ow) > 0:
        return int(ow)
    # Raw pymisha model protocol: let pymisha probe geometry (cached weakly per object)
    if hasattr(pm, "_model_vt"):
        _seq_len, _bin_size, bins, _span = pm._model_vt.model_geometry(model_obj, "probe")
        return int(bins)
    seq_len = int(getattr(model_obj, "seq_len", 1000))
    bin_size = int(getattr(model_obj, "bin_size", 1))
    return max(1, seq_len // max(1, bin_size))


def build_model_record(
    *,
    alias: str,
    adapter: str,
    runner: Any,
    path: str | None = None,
    device: str | None = None,
    amp_dtype: str | None = None,
    stride: int | None = None,
    cond: int | str | None = None,
    track_idx: int | None = None,
    group_idx: int | None = None,
    bias_center: Any = None,
) -> dict[str, Any]:
    """Package a loaded runner / pymisha model object with introspected metadata."""
    alias_clean = sanitize_alias(alias)
    if not _ALIAS_RE.match(alias_clean):
        raise ValueError(f"Invalid model alias '{alias}'.")

    seq_len = int(getattr(runner, "seq_len"))
    bin_size = int(getattr(runner, "bin_size"))
    out_window = _probe_out_window(runner)
    out_span = out_window * bin_size
    eff_stride = int(stride) if stride is not None else int(getattr(runner, "stride", None) or out_span)
    if eff_stride <= 0 or eff_stride > out_span or eff_stride % bin_size != 0:
        raise ValueError(
            f"stride={eff_stride} must be a positive multiple of bin_size={bin_size} "
            f"and <= output span ({out_span} bp)."
        )

    # Ensure runner.stride reflects effective stride when mutable
    if hasattr(runner, "stride"):
        try:
            runner.stride = eff_stride
        except Exception:
            pass

    if adapter == "cuthead":
        heads = inspect_cuthead_heads(runner)
        cond_names = [str(c) for c in (getattr(getattr(runner, "model", None), "cond_names", None) or [])]
        n_cond = int(getattr(getattr(runner, "model", None), "n_cond", len(cond_names) or 1))
        if not cond_names:
            cond_names = [f"cond_{i}" for i in range(n_cond)]
        extra_meta: dict[str, Any] = {
            "cond": int(getattr(runner, "cond", 0)),
            "cond_names": cond_names,
            "is_multiscale": bool(getattr(runner, "_is_multiscale", False)),
            "has_bank": bool(getattr(runner, "_has_bank", False)),
            "bank_size": int(getattr(runner, "_K", 0)),
            "requires_bias_center": bool(getattr(runner, "_requires_bias_center", False)),
            "bias_center": getattr(runner, "fixed_bias_mean", getattr(runner, "_fixed_bias_mean", bias_center)),
            "bias_center_mode": str(
                getattr(getattr(getattr(runner, "model", None), "mnase_bias", None), "center_mode", "unknown")
            ),
        }
    elif adapter == "cherimoya":
        heads = inspect_cherimoya_heads(runner)
        sgs = getattr(getattr(runner, "model", None), "signal_groups", None)
        extra_meta = {
            "track_idx": int(getattr(runner, "track_idx", 0 if track_idx is None else track_idx)),
            "group_idx": int(getattr(runner, "group_idx", 0 if group_idx is None else group_idx)),
            "signal_groups": [int(x) for x in sgs] if (sgs is not None and len(sgs) > 0) else None,
        }
    elif adapter == "alphagenome":
        heads = inspect_alphagenome_heads(runner)
        hic_heads = inspect_alphagenome_hic_heads(runner)
        mod_counts: dict[str, int] = {}
        for h in heads:
            g = h["group"]
            mod_counts[g] = mod_counts.get(g, 0) + 1
        extra_meta = {
            "organism": str(getattr(runner, "organism", "mouse")),
            "organism_index": int(getattr(runner, "organism_index", 1)),
            "resolution": int(getattr(runner, "resolution", bin_size)),
            "metadata_path": getattr(runner, "metadata_path", None),
            "max_windows": default_alphagenome_max_windows(seq_len),
            "modality_counts": mod_counts,
            "supports_hic": bool(getattr(runner, "supports_contact_maps", False) and hic_heads),
            "hic_bin_size": 2048,
            "hic_heads": hic_heads,
        }
    else:
        heads = inspect_generic_heads(runner)
        extra_meta = {}

    dev_str = device or str(getattr(runner, "device", "cpu"))
    amp_raw = getattr(runner, "amp_dtype", amp_dtype)
    amp_str = None if amp_raw is None else str(amp_raw).replace("torch.", "")
    vplot_2d_meta = inspect_model_2d_geometry(runner)

    rec: dict[str, Any] = {
        "alias": alias_clean,
        "adapter": adapter,
        "path": str(path) if path is not None else None,
        "runner": runner,
        "device": dev_str,
        "amp_dtype": amp_str,
        "rc_average": bool(getattr(runner, "rc_average", False)),
        "batch_size": int(getattr(runner, "batch_size", DEFAULT_MODEL_BATCH_SIZE)),
        "stride": eff_stride,
        "seq_len": seq_len,
        "bin_size": bin_size,
        "out_window": out_window,
        "out_span": out_span,
        "has_cache_key": getattr(runner, "cache_key", None) is not None,
        "heads": heads,
        **vplot_2d_meta,
        **extra_meta,
    }
    rec["recommended_heads"] = recommended_heads_for(rec)
    return rec


def serialize_model_record(
    rec: dict[str, Any],
    registered_vtracks: dict[str, dict[str, Any]],
    max_model_windows: int = DEFAULT_MAX_MODEL_WINDOWS,
) -> dict[str, Any]:
    """Return JSON-safe summary of a loaded model for the frontend."""
    runner = rec["runner"]
    alias = rec["alias"]
    # Map (head, edit_id=None) -> registered vtrack name
    base_vts: dict[str, str] = {}
    all_vts: list[dict[str, Any]] = []
    for vt_name, spec in registered_vtracks.items():
        if spec.get("model_alias") != alias:
            continue
        all_vts.append(spec)
        if not spec.get("edit_id"):
            base_vts[spec["head"]] = vt_name

    heads_out = []
    for h in rec["heads"]:
        item = dict(h)
        item["vtrack"] = base_vts.get(h["name"])
        heads_out.append(item)

    model_max_win = rec.get("max_windows")
    eff_max_win = min(int(max_model_windows), int(model_max_win)) if model_max_win is not None else int(max_model_windows)

    out: dict[str, Any] = {
        "alias": alias,
        "adapter": rec["adapter"],
        "path": rec["path"],
        "device": rec["device"],
        "amp_dtype": rec["amp_dtype"],
        "rc_average": rec["rc_average"],
        "batch_size": rec["batch_size"],
        "stride": rec["stride"],
        "seq_len": rec["seq_len"],
        "bin_size": rec["bin_size"],
        "out_window": rec["out_window"],
        "out_span": rec["out_span"],
        "max_span_bp": max_span_for_windows(eff_max_win, rec["out_span"], rec["stride"]),
        "effective_max_windows": eff_max_win,
        "has_cache_key": getattr(runner, "cache_key", None) is not None,
        "n_forward_passes": int(getattr(runner, "n_forward_passes", 0)),
        "n_windows_scored": int(getattr(runner, "n_windows_scored", 0)),
        "n_emb_cache_hits": int(getattr(runner, "n_emb_cache_hits", 0)),
        "heads": heads_out,
        "recommended_heads": rec.get("recommended_heads", []),
        "vtracks": all_vts,
    }
    for k in (
        "cond",
        "cond_names",
        "is_multiscale",
        "has_bank",
        "bank_size",
        "requires_bias_center",
        "bias_center",
        "bias_center_mode",
        "track_idx",
        "group_idx",
        "signal_groups",
        "organism",
        "organism_index",
        "resolution",
        "metadata_path",
        "max_windows",
        "modality_counts",
        "supports_hic",
        "hic_bin_size",
        "hic_heads",
        "supports_2d",
        "vplot_len_min",
        "vplot_len_max",
        "vplot_len_step",
        "vplot_n_len_bins",
    ):
        if k in rec:
            out[k] = rec[k]
    return out


def _patch_cuthead_v080_runner(runner: Any) -> Any:
    """Compat shim for cuthead_v4 v0.8.0 3D per-condition BaseFields / u_P_all.

    In cuthead_v4 v0.8.0, ``BaseFields.O``, ``P_nuc``, ``h_nuc``, and
    ``local_heads.dna_raw()[1]`` (``u_P_all``) have shape ``(B, n_cond, L)``
    instead of ``(B, L)``. Older ``pymisha_nn.CutHeadV4Runner`` slices them
    assuming 2D ``(B, L)``. This wrapper transparently projects condition
    ``runner.cond`` when ``ndim == 3`` and safely re-binds across ``_with_cond``
    even if the clone shallow-copies ``__dict__``.
    """
    if getattr(runner, "_mb_v080_patched_id", None) == id(runner):
        return runner

    import dataclasses
    import types

    cls = type(runner)
    cls_from_base = getattr(cls, "_forward_from_base", None)
    if callable(cls_from_base):

        def _compat_from_base(self: Any, x_t: Any, base: Any, heads: Any) -> Any:
            ci = int(getattr(self, "cond", 0))
            if dataclasses.is_dataclass(base):
                updates: dict[str, Any] = {}
                for fname in ("O", "P_nuc", "h_nuc"):
                    val = getattr(base, fname, None)
                    if val is not None and getattr(val, "ndim", 0) == 3:
                        updates[fname] = val[:, ci]
                if updates:
                    base = dataclasses.replace(base, **updates)
            elif isinstance(base, (tuple, list)) and len(base) >= 7:
                items = list(base)
                changed = False
                changed_idxs: list[int] = []
                for idx in (0, 4, 5):
                    val = items[idx]
                    if val is not None and getattr(val, "ndim", 0) == 3:
                        items[idx] = val[:, ci]
                        changed = True
                        changed_idxs.append(idx)
                if changed:
                    if hasattr(base, "_fields") and hasattr(base, "_replace"):
                        fields = base._fields
                        base = base._replace(**{fields[i]: items[i] for i in changed_idxs if i < len(fields)})
                    elif isinstance(base, list):
                        base = items
                    else:
                        base = tuple(items)
            return cls_from_base(self, x_t, base, heads)

        runner._forward_from_base = types.MethodType(_compat_from_base, runner)

    cls_dna_only = getattr(cls, "_forward_dna_only", None)
    if callable(cls_dna_only):

        def _compat_dna_only(self: Any, x_t: Any, heads: Any) -> Any:
            head_list = list(heads)
            want_up = "u_P" in head_list
            if not want_up or not hasattr(getattr(self.model, "local_heads", None), "dna_raw"):
                return cls_dna_only(self, x_t, head_list)
            other_heads = [h for h in head_list if h != "u_P"]
            out = cls_dna_only(self, x_t, other_heads) if other_heads else {}
            import torch

            with torch.inference_mode(), self._autocast_ctx():
                x_loc = self._local_dna(x_t)
                raw_local = self.model.local_heads.dna_raw(x_loc)
                u_p_all = raw_local[1]
                local_len = int(u_p_all.shape[-1])
                out_w = int(getattr(self, "out_window", 1000))
                if local_len < out_w:
                    raise ValueError(
                        f"local_heads.dna_raw() returned length {local_len} < out_window {out_w}."
                    )
                crop = (local_len - out_w) // 2
                sl = slice(crop, crop + out_w)
                if getattr(u_p_all, "ndim", 0) == 3:
                    u_p = u_p_all[:, int(self.cond), sl]
                else:
                    u_p = u_p_all[:, sl]
                out["u_P"] = u_p.detach().float()
            return {h: out[h] for h in head_list}

        runner._forward_dna_only = types.MethodType(_compat_dna_only, runner)

    cls_with_cond = getattr(cls, "_with_cond", None)
    if callable(cls_with_cond):

        def _compat_with_cond(self: Any, *args: Any, **kwargs: Any) -> Any:
            cloned = cls_with_cond(self, *args, **kwargs)
            return _patch_cuthead_v080_runner(cloned)

        runner._with_cond = types.MethodType(_compat_with_cond, runner)

    runner._mb_v080_patched_id = id(runner)
    return runner


def load_cuthead_record(
    path: str | Path,
    *,
    alias: str | None = None,
    cond: int | str = 0,
    bias_center: str | float | None = None,
    rc_average: bool = True,
    device: str = "auto",
    amp_dtype: str | None = "auto",
    batch_size: int = DEFAULT_MODEL_BATCH_SIZE,
    stride: int | None = None,
    pymisha_nn_dir: str | None = None,
    cuthead_pkg_dir: str | None = None,
    allow_runtime_load: bool = True,
    models_root: Path | None = None,
    from_cli: bool = True,
) -> dict[str, Any]:
    """Load a CutHeadV4 checkpoint or single run directory via pymisha_nn."""
    pmnn = import_pymisha_nn(pymisha_nn_dir)
    pkg_dir = resolve_cuthead_pkg_dir(cuthead_pkg_dir)
    eff_device = resolve_device(device)
    eff_amp = resolve_amp_dtype(amp_dtype, eff_device)
    bs = max(1, int(batch_size))

    p = Path(path).expanduser().resolve()
    resolved_ckpt = pmnn.adapters._resolve_cuthead_checkpoint_path(str(p))
    resolved_ckpt = str(
        validate_checkpoint_path(
            resolved_ckpt,
            allow_runtime_load=allow_runtime_load,
            models_root=models_root,
            from_cli=from_cli,
        )
    )
    inferred_alias = alias
    if not inferred_alias:
        if p.is_dir():
            inferred_alias = p.parent.name if p.name == "model" else p.name
        else:
            stem = p.name
            for suf in (".best.pt", ".pt", ".ckpt"):
                if stem.endswith(suf):
                    stem = stem[: -len(suf)]
                    break
            if stem == "best" and p.parent.name == "model":
                stem = p.parent.parent.name
            elif stem == "best":
                stem = p.parent.name
            inferred_alias = stem

    runner = pmnn.CutHeadV4Runner(
        resolved_ckpt,
        cond=cond,
        bias_center=bias_center,
        device=eff_device,
        amp_dtype=eff_amp,
        rc_average=bool(rc_average),
        batch_size=bs,
        stride=stride,
        cuthead_pkg_dir=pkg_dir,
    )
    _patch_cuthead_v080_runner(runner)
    return build_model_record(
        alias=inferred_alias,
        adapter="cuthead",
        runner=runner,
        path=resolved_ckpt,
        device=eff_device,
        amp_dtype=eff_amp,
        stride=stride,
        cond=cond,
        bias_center=bias_center,
    )


def discover_cuthead_directory(
    run_root: str | Path,
    *,
    pymisha_nn_dir: str | None = None,
) -> dict[str, str]:
    """Discover trained CutHeadV4 runs under a parent directory."""
    pmnn = import_pymisha_nn(pymisha_nn_dir)
    return dict(pmnn.discover_cuthead_runs(str(Path(run_root).expanduser().resolve())))


def load_cherimoya_record(
    path: str | Path,
    *,
    alias: str | None = None,
    in_window: int = 2114,
    out_window: int = 1000,
    track_idx: int = 0,
    group_idx: int | None = None,
    rc_average: bool = True,
    device: str = "auto",
    amp_dtype: str | None = "auto",
    batch_size: int = DEFAULT_MODEL_BATCH_SIZE,
    stride: int | None = None,
    allow_unsafe_pickle: bool = False,
    pymisha_nn_dir: str | None = None,
) -> dict[str, Any]:
    """Load a Cherimoya `.torch` checkpoint via pymisha_nn."""
    pmnn = import_pymisha_nn(pymisha_nn_dir)
    eff_device = resolve_device(device)
    eff_amp = resolve_amp_dtype(amp_dtype, eff_device)
    bs = max(1, int(batch_size))

    p = Path(path).expanduser().resolve()
    inferred_alias = alias or p.stem
    runner = pmnn.CherimoyaRunner(
        str(p),
        in_window=int(in_window),
        out_window=int(out_window),
        track_idx=int(track_idx),
        group_idx=group_idx,
        device=eff_device,
        amp_dtype=eff_amp,
        rc_average=bool(rc_average),
        batch_size=bs,
        stride=stride,
        allow_unsafe_pickle=bool(allow_unsafe_pickle),
    )
    return build_model_record(
        alias=inferred_alias,
        adapter="cherimoya",
        runner=runner,
        path=str(p),
        device=eff_device,
        amp_dtype=eff_amp,
        stride=stride,
        track_idx=track_idx,
        group_idx=group_idx,
    )


def load_alphagenome_record(
    path: str | Path,
    *,
    alias: str | None = None,
    organism: str = "mouse",
    in_window: int = 131_072,
    out_span: int | None = None,
    resolution: int = 1,
    metadata_path: str | Path | None = None,
    rc_average: bool = False,
    device: str = "auto",
    amp_dtype: str | None = "auto",
    batch_size: int | None = None,
    stride: int | None = None,
    max_windows: int | None = None,
    pymisha_nn_dir: str | None = None,
    allow_runtime_load: bool = True,
    models_root: Path | None = None,
    from_cli: bool = True,
) -> dict[str, Any]:
    """Load a pretrained AlphaGenome PyTorch checkpoint via ``pymisha_nn.AlphaGenomeRunner``."""
    pmnn = import_pymisha_nn(pymisha_nn_dir)
    if not hasattr(pmnn, "AlphaGenomeRunner"):
        raise RuntimeError(
            "Loaded pymisha_nn does not provide AlphaGenomeRunner. "
            "Update pymisha_nn or point --pymisha-nn-dir at the latest checkout."
        )
    eff_device = resolve_device(device)
    eff_amp = resolve_amp_dtype(amp_dtype, eff_device)

    resolved_weights = pmnn.resolve_alphagenome_weights_path(str(Path(path).expanduser().resolve()))
    resolved_weights = str(
        validate_checkpoint_path(
            resolved_weights,
            allow_runtime_load=allow_runtime_load,
            models_root=models_root,
            from_cli=from_cli,
        )
    )
    resolved_meta: str | None = None
    if metadata_path is not None and str(metadata_path).strip():
        resolved_meta = str(
            validate_checkpoint_path(
                metadata_path,
                allow_runtime_load=allow_runtime_load,
                models_root=models_root,
                from_cli=from_cli,
            )
        )

    runner = pmnn.AlphaGenomeRunner(
        resolved_weights,
        organism=organism,
        in_window=int(in_window),
        out_span=None if out_span is None else int(out_span),
        resolution=int(resolution),
        metadata_path=resolved_meta,
        device=eff_device,
        amp_dtype=eff_amp,
        rc_average=bool(rc_average),
        batch_size=None if batch_size is None else max(1, int(batch_size)),
        stride=None if stride is None else int(stride),
    )
    inferred_alias = alias or f"ag_{runner.organism}"
    rec = build_model_record(
        alias=inferred_alias,
        adapter="alphagenome",
        runner=runner,
        path=resolved_weights,
        device=eff_device,
        amp_dtype=eff_amp,
        stride=stride,
    )
    if max_windows is not None:
        rec["max_windows"] = max(1, min(4096, int(max_windows)))
    return rec


def load_model_from_python_spec(spec: str) -> tuple[str | None, Any]:
    """Load a pymisha model / ModelRunner via CLI spec `[alias=]module_or_file.py:callable`.

    CLI-only helper: intentionally never exposed to HTTP requests.
    """
    raw = spec.strip()
    alias: str | None = None
    target = raw
    if "=" in raw:
        maybe_alias, rest = raw.split("=", 1)
        if _ALIAS_RE.match(maybe_alias.strip()):
            alias = maybe_alias.strip()
            target = rest.strip()
    if ":" not in target:
        raise ValueError(
            f"Invalid --model-loader spec {spec!r}; expected '[alias=]path/to/file.py:factory' "
            "or '[alias=]package.module:factory'."
        )
    mod_part, fn_name = target.rsplit(":", 1)
    mod_part = mod_part.strip()
    fn_name = fn_name.strip()
    if not mod_part or not fn_name:
        raise ValueError(f"Invalid --model-loader spec {spec!r}.")

    p = Path(mod_part).expanduser()
    if p.suffix == ".py" or p.exists():
        resolved = p.resolve()
        if not resolved.exists():
            raise FileNotFoundError(f"Model loader script not found: {resolved}")
        digest = hashlib.sha256(str(resolved).encode("utf-8")).hexdigest()[:12]
        mod_name = f"_mb_loader_{sanitize_alias(resolved.stem)}_{digest}"
        spec_obj = importlib.util.spec_from_file_location(mod_name, resolved)
        if spec_obj is None or spec_obj.loader is None:
            raise ImportError(f"Could not load Python module from {resolved}")
        mod = importlib.util.module_from_spec(spec_obj)
        sys.modules[mod_name] = mod
        try:
            spec_obj.loader.exec_module(mod)
        except Exception:
            sys.modules.pop(mod_name, None)
            raise
        if alias is None:
            alias = sanitize_alias(resolved.stem)
    else:
        mod = importlib.import_module(mod_part)
        if alias is None:
            alias = sanitize_alias(fn_name)

    attr = getattr(mod, fn_name, None)
    if attr is None:
        raise AttributeError(f"Model loader '{mod_part}' has no attribute '{fn_name}'.")
    obj = attr() if (inspect.isclass(attr) or (callable(attr) and not hasattr(attr, "score"))) else attr
    missing = [a for a in ("seq_len", "bin_size", "track_names", "score") if not hasattr(obj, a)]
    if missing:
        raise ValueError(
            f"Model returned by '{spec}' is missing pymisha model protocol attributes: {', '.join(missing)}."
        )
    return alias, obj


def parse_cli_alias_path(raw: str) -> tuple[str | None, str]:
    """Parse CLI `[alias=]PATH` where alias is a simple identifier prefix."""
    s = raw.strip()
    if "=" in s:
        left, right = s.split("=", 1)
        if _ALIAS_RE.match(left.strip()) and right.strip():
            return left.strip(), right.strip()
    return None, s


# ---------------------------------------------------------------------------
# In-silico sequence edits (pymisha >= 0.31.0 edits=)
# ---------------------------------------------------------------------------

VALID_EDIT_OPS = {"implant", "delete", "insert", "revcomp", "shuffle"}
VALID_ANCHORS = {"center", "left", "right", None}
_DNA_RE = re.compile(r"^[ACGTNacgtn]+$")


def build_sequence_edit(
    *,
    edit_id: str,
    name: str,
    ops: list[dict[str, Any]],
    anchor: str | None,
    resolve_chrom_fn: Any,
    chrom_sizes: dict[str, int],
) -> dict[str, Any]:
    """Validate edit operations, extract reference previews, and build a pymisha edits DataFrame.

    Caller must hold the engine lock because ``pm.gseq_extract`` / ``pm.gseq_shuffle`` are called.
    """
    if not pymisha_supports_models():
        raise RuntimeError(
            f"In-silico sequence edits require pymisha >= 0.31.0 (installed: {getattr(pm, '__version__', 'unknown')})."
        )
    if anchor not in VALID_ANCHORS:
        raise ValueError("anchor must be 'center', 'left', 'right', or null.")
    if not ops or not isinstance(ops, list):
        raise ValueError("At least one edit operation is required.")
    if len(ops) > MAX_EDIT_OPS:
        raise ValueError(f"At most {MAX_EDIT_OPS} edit operations are allowed per edit set.")

    rows: list[pd.DataFrame] = []
    normalized_ops: list[dict[str, Any]] = []
    literal_ops: list[tuple[str, int, int, str]] = []
    spans_by_chrom: dict[str, list[tuple[int, int]]] = {}

    for i, raw in enumerate(ops):
        if not isinstance(raw, dict):
            raise ValueError(f"Edit operation #{i + 1} must be an object.")
        op = str(raw.get("op") or "").strip().lower()
        if op not in VALID_EDIT_OPS:
            raise ValueError(f"Unsupported edit op {op!r}; expected one of {sorted(VALID_EDIT_OPS)}.")

        raw_chrom = str(raw.get("chrom") or "").strip()
        chrom = resolve_chrom_fn(raw_chrom)
        if chrom is None:
            raise ValueError(f"Unknown chromosome in edit #{i + 1}: {raw_chrom!r}")
        chrom_len = int(chrom_sizes[chrom])

        try:
            start = int(raw["start"])
        except (KeyError, TypeError, ValueError, OverflowError) as exc:
            raise ValueError(f"Edit #{i + 1} requires an integer 'start' coordinate.") from exc
        if start < 0 or start > chrom_len:
            raise ValueError(f"Edit #{i + 1} start ({start}) is outside {chrom} [0, {chrom_len}].")

        if op == "insert":
            if anchor is None and start == chrom_len:
                raise ValueError(
                    f"Insert edit #{i + 1} at chromosome end ({chrom_len}) has zero overwrite span with anchor=None."
                )
            seq = re.sub(r"\s+", "", str(raw.get("seq") or "")).upper()
            if not seq or not _DNA_RE.match(seq):
                raise ValueError(f"Insert edit #{i + 1} requires a non-empty DNA sequence (A/C/G/T/N).")
            if len(seq) > MAX_EDIT_SPAN_BP:
                raise ValueError(f"Insert sequence exceeds {MAX_EDIT_SPAN_BP:,} bp limit.")
            end = start
            # Build insert row directly with exact position
            part = pd.DataFrame(
                {"chrom": [chrom], "start": [start], "end": [start], "op": ["seq"], "seq": [seq]}
            )
            ref_preview = ""
            alt_preview = seq
            full_alt = seq
            norm_op = {
                "op": "insert",
                "chrom": chrom,
                "start": start,
                "end": start,
                "seq": seq,
                "ref_seq": ref_preview,
                "alt_seq": alt_preview[:200],
                "length_delta": 0 if anchor is None else len(seq),
            }
        else:
            raw_end = raw.get("end")
            if raw_end is None and op == "implant":
                seq_tmp = re.sub(r"\s+", "", str(raw.get("seq") or "")).upper()
                end = start + len(seq_tmp)
            else:
                try:
                    end = int(raw_end)
                except (TypeError, ValueError, OverflowError) as exc:
                    raise ValueError(f"Edit #{i + 1} requires an integer 'end' coordinate.") from exc

            if end <= start or end > chrom_len:
                raise ValueError(
                    f"Edit #{i + 1} interval [{start}, {end}) is invalid for {chrom} (size {chrom_len:,})."
                )
            span = end - start
            if span > MAX_EDIT_SPAN_BP:
                raise ValueError(f"Edit #{i + 1} span ({span:,} bp) exceeds {MAX_EDIT_SPAN_BP:,} bp limit.")

            iv = pm.gintervals(chrom, start, end)
            ref_seq = str(pm.gseq_extract(iv)[0]).upper()

            if op == "delete":
                part = pm.gseq_edit_delete(iv)
                alt_seq = ""
                full_alt = ""
                norm_op = {
                    "op": "delete",
                    "chrom": chrom,
                    "start": start,
                    "end": end,
                    "ref_seq": ref_seq[:200],
                    "alt_seq": "",
                    "length_delta": 0 if anchor is None else -span,
                }
            elif op == "revcomp":
                part = pm.gseq_edit_revcomp(iv)
                alt_seq = str(pm.gseq_revcomp(ref_seq)).upper()
                full_alt = alt_seq
                norm_op = {
                    "op": "revcomp",
                    "chrom": chrom,
                    "start": start,
                    "end": end,
                    "ref_seq": ref_seq[:200],
                    "alt_seq": alt_seq[:200],
                    "length_delta": 0,
                }
            elif op == "shuffle":
                try:
                    raw_k = raw.get("k")
                    k = max(1, min(6, int(raw_k) if raw_k is not None else 2))
                    raw_seed = raw.get("seed")
                    seed = int(raw_seed) if raw_seed is not None else 60427
                except (TypeError, ValueError, OverflowError) as exc:
                    raise ValueError(f"Edit #{i + 1} shuffle requires integer 'k' and 'seed'.") from exc
                # Compute deterministic k-mer-preserving shuffle in pure pymisha (no torch required)
                # and materialize as an exact implant edit so WT vs shuffled bases are visible.
                alt_seq = str(pm.gseq_shuffle(ref_seq, k=k, seed=seed)).upper()
                full_alt = alt_seq
                part = pm.gseq_edit_implant(iv, [alt_seq])
                norm_op = {
                    "op": "shuffle",
                    "chrom": chrom,
                    "start": start,
                    "end": end,
                    "k": k,
                    "seed": seed,
                    "ref_seq": ref_seq[:200],
                    "alt_seq": alt_seq[:200],
                    "length_delta": 0,
                }
            else:  # implant / substitute / replace
                seq = re.sub(r"\s+", "", str(raw.get("seq") or "")).upper()
                if not seq or not _DNA_RE.match(seq):
                    raise ValueError(
                        f"Implant edit #{i + 1} requires a non-empty DNA sequence (A/C/G/T/N)."
                    )
                if len(seq) > MAX_EDIT_SPAN_BP:
                    raise ValueError(f"Implant sequence exceeds {MAX_EDIT_SPAN_BP:,} bp limit.")
                if len(seq) == span:
                    part = pm.gseq_edit_implant(iv, [seq])
                else:
                    # Length-changing replacement
                    part = pd.DataFrame(
                        {"chrom": [chrom], "start": [start], "end": [end], "op": ["seq"], "seq": [seq]}
                    )
                full_alt = seq
                norm_op = {
                    "op": "implant",
                    "chrom": chrom,
                    "start": start,
                    "end": end,
                    "seq": seq,
                    "ref_seq": ref_seq[:200],
                    "alt_seq": seq[:200],
                    "length_delta": 0 if anchor is None else (len(seq) - span),
                }

        # Check non-overlap on same chromosome (matches pymisha's edit rule).
        # With anchor=None, each edit overwrites [start, min(chrom_len, start + max(end - start, len(alt)))).
        if anchor is None:
            chk_s = start
            chk_e = min(chrom_len, start + max(end - start, len(full_alt)))
        else:
            chk_s, chk_e = start, end
        prev_spans = spans_by_chrom.setdefault(chrom, [])
        for ps, pe in prev_spans:
            if anchor is not None and op == "insert" and ps == pe:
                continue  # multiple insertions at same coordinate are allowed in pymisha
            if chk_s < pe and ps < chk_e:
                suffix = (
                    " (with anchor=None an edit covers the wider of its span and its bases)"
                    if anchor is None
                    else ""
                )
                raise ValueError(
                    f"Overlapping edits on {chrom}: [{ps}, {pe}) and [{chk_s}, {chk_e}){suffix}."
                )
        prev_spans.append((chk_s, chk_e))

        rows.append(part)
        normalized_ops.append(norm_op)
        literal_ops.append((chrom, start, end, full_alt))

    edit_df = pd.concat(rows, ignore_index=True)
    edit_df = edit_df.sort_values(["chrom", "start", "end"], kind="mergesort").reset_index(drop=True)
    literal_ops.sort(key=lambda x: (x[0], x[1], x[2]))
    return {
        "id": edit_id,
        "name": name.strip() or edit_id,
        "anchor": anchor,
        "ops": normalized_ops,
        "_df": edit_df,
        "_literal_ops": literal_ops,
    }


def serialize_sequence_edit(rec: dict[str, Any]) -> dict[str, Any]:
    """Return JSON-safe view of a stored sequence edit."""
    return {
        "id": rec["id"],
        "name": rec["name"],
        "anchor": rec["anchor"],
        "ops": rec["ops"],
    }


# ---------------------------------------------------------------------------
# Predicted 2D Fragment / V-Plot support (CutHeadV4.predict_2d_vplot & custom)
# ---------------------------------------------------------------------------


def _resolve_predict_2d_fn(runner: Any) -> tuple[Any, bool]:
    """Return ``(predict_2d_vplot_fn, is_raw_model)``."""
    fn = getattr(runner, "predict_2d_vplot", None)
    if callable(fn):
        return fn, False
    inner = getattr(runner, "model", None)
    fn2 = getattr(inner, "predict_2d_vplot", None)
    if callable(fn2):
        return fn2, True
    return None, False


def _find_predict_2d_fn(runner: Any) -> Any:
    return _resolve_predict_2d_fn(runner)[0]


def inspect_model_2d_geometry(runner: Any) -> dict[str, Any]:
    """Introspect whether a runner/model exposes 2D V-plot prediction and its length grid."""
    if _find_predict_2d_fn(runner) is None:
        return {"supports_2d": False}

    inner = getattr(runner, "model", None)
    phys = None
    if inner is not None:
        pc = getattr(inner, "physics_c", None)
        if pc is not None and len(pc) > 0:
            phys = pc[0]
        else:
            phys = getattr(inner, "physics", None)

    def _pick_int(names: tuple[str, ...], default: int) -> int:
        for obj in (runner, inner, phys):
            if obj is None:
                continue
            for nm in names:
                v = getattr(obj, nm, None)
                if isinstance(v, (int, np.integer)) and int(v) > 0:
                    return int(v)
        return default

    len_min = _pick_int(("vplot_len_min", "len_min", "LEN_MIN"), 40)
    len_step = _pick_int(("vplot_len_step", "len_step", "len_bin", "LEN_BIN"), 4)
    n_len_bins = _pick_int(("vplot_n_len_bins", "n_len_bins", "N_LEN_BINS"), 64)
    return {
        "supports_2d": True,
        "vplot_len_min": len_min,
        "vplot_len_max": len_min + n_len_bins * len_step,
        "vplot_len_step": len_step,
        "vplot_n_len_bins": n_len_bins,
    }


def _fetch_ref_padded(chrom: str, a: int, b: int, chrom_len: int) -> str:
    """Extract reference DNA on [a, b), padding out-of-chromosome coords with 'N'."""
    length = max(0, b - a)
    if length == 0:
        return ""
    clamped_a = max(0, min(chrom_len, a))
    clamped_b = max(clamped_a, min(chrom_len, b))
    left_n = max(0, clamped_a - a)
    right_n = max(0, b - clamped_b)
    if clamped_b > clamped_a:
        core = str(pm.gseq_extract(pm.gintervals(chrom, clamped_a, clamped_b))[0]).upper()
    else:
        core = ""
    out = ("N" * left_n) + core + ("N" * right_n)
    if len(out) < length:
        out += "N" * (length - len(out))
    return out[:length]


def _private_edited_ohe(
    chrom_ops_full: list[tuple[str, int, int, str]],
    chrom_idx: int,
    chrom_names: list[str],
    win_starts: list[int],
    seq_len: int,
    anchor: str | None,
) -> np.ndarray:
    """One-hot edited windows through pymisha's private helpers (checked against pymisha 0.36)."""
    raw_df = pd.DataFrame(
        {
            "chrom": [c for c, _, _, _ in chrom_ops_full],
            "start": [s for _, s, _, _ in chrom_ops_full],
            "end": [e for _, _, e, _ in chrom_ops_full],
            "op": ["seq"] * len(chrom_ops_full),
            "seq": [alt for _, _, _, alt in chrom_ops_full],
        }
    )
    lit_df = pm._vt_edits.literal(raw_df, anchor=anchor, name="vplot2d")
    ws_arr = np.asarray(win_starts, dtype=np.int64)
    w = pm._model_vt.Windows(
        chrom=np.full(len(ws_arr), chrom_idx, dtype=np.int64),
        seq_start=ws_arr,
        pred_start=ws_arr,
        pred_end=ws_arr + seq_len,
    )
    codes, _ = pm._model_vt.edited_codes(w, chrom_names, seq_len, lit_df, None, anchor)
    codes_arr = np.asarray(codes, dtype=np.int64)
    if codes_arr.shape != (len(ws_arr), seq_len):
        raise TypeError(f"edited_codes returned shape {codes_arr.shape}")
    codes_c = np.clip(codes_arr, 0, 4)
    return np.ascontiguousarray(_CODE_OHE_LUT[codes_c].transpose(0, 2, 1))


def extract_window_ohe_batch(
    chrom: str,
    win_starts: list[int],
    seq_len: int,
    chrom_len: int,
    *,
    literal_ops: list[tuple[str, int, int, str]] | None = None,
    anchor: str | None = "center",
    chrom_names: list[str] | None = None,
) -> np.ndarray:
    """Extract a batch of ``(B, 4, seq_len)`` float32 one-hot DNA windows with optional edits.

    Uses ``pymisha._vt_edits.literal`` + ``pymisha._model_vt.edited_codes`` when available
    for exact 1D-vs-2D sequence parity across all anchors (``"center"``, ``"left"``,
    ``"right"``, ``None``), with a pure-Python fallback if those helpers are absent or
    their signatures changed. ``chrom_names`` (the DB's canonical chromosome names) avoids
    a ``pm.gintervals_all()`` call per batch.

    Caller must hold the engine lock (calls ``pm.gseq_extract``).
    """
    if not win_starts:
        return np.zeros((0, 4, seq_len), dtype=np.float32)

    chrom_ops_full = sorted(
        [(c, s, e, alt) for (c, s, e, alt) in (literal_ops or []) if c == chrom],
        key=lambda x: (x[1], x[2]),
    )
    if (
        chrom_ops_full
        and hasattr(pm, "_model_vt")
        and hasattr(pm._model_vt, "edited_codes")
        and hasattr(pm, "_vt_edits")
        and hasattr(pm._vt_edits, "literal")
    ):
        if chrom_names is None:
            chrom_names = pm.gintervals_all()["chrom"].astype(str).tolist()
        if chrom in chrom_names:
            try:
                return _private_edited_ohe(
                    chrom_ops_full, chrom_names.index(chrom), chrom_names, win_starts, seq_len, anchor
                )
            except (TypeError, AttributeError) as exc:
                # pymisha's private helpers changed shape: use the public-API fallback below.
                log.warning(
                    "pymisha private edit helpers are incompatible (%s: %s); "
                    "using the pure-Python edit fallback.",
                    type(exc).__name__,
                    exc,
                )

    # Pure-Python fallback (matches pymisha semantics for all anchors including None)
    chrom_ops = [(s, e, alt) for (_, s, e, alt) in chrom_ops_full]
    widened_ops: list[tuple[int, int, str]] = []
    if anchor is None and chrom_ops:
        for s, e, alt in chrom_ops:
            fill = max(0, e - s - len(alt))
            after = (
                _fetch_ref_padded(chrom, e, min(chrom_len, e + fill), chrom_len)
                if (fill > 0 and e < chrom_len)
                else ""
            )
            eff_e = min(chrom_len, s + max(e - s, len(alt)))
            eff_len = eff_e - s
            if eff_len <= 0:
                continue
            eff_alt = (alt + after).ljust(eff_len, "N")[:eff_len]
            widened_ops.append((s, eff_e, eff_alt))
        widened_ops.sort(key=lambda x: (x[0], x[1]))
        for idx in range(1, len(widened_ops)):
            ps, pe, _ = widened_ops[idx - 1]
            cs, ce, _ = widened_ops[idx]
            if cs < pe:
                raise ValueError(
                    f"Overlapping edits on {chrom}: [{ps}, {pe}) and [{cs}, {ce}) "
                    "(with anchor=None an edit covers the wider of its span and its bases)."
                )

    def _local_meeting(ws: int, we: int) -> list[tuple[int, int, str]]:
        reach = 0
        prev: list[tuple[int, int, str]] = []
        while True:
            cur = [op for op in chrom_ops if op[1] >= ws - reach and op[0] <= we + reach]
            if not cur:
                return []
            new_reach = sum(max(0, e - s - len(alt)) for s, e, alt in cur)
            if len(cur) == len(prev) and new_reach == reach:
                return cur
            prev = cur
            reach = new_reach

    batch = np.zeros((len(win_starts), 4, seq_len), dtype=np.float32)
    for bi, ws in enumerate(win_starts):
        we = ws + seq_len
        if anchor is None:
            buf = list(_fetch_ref_padded(chrom, ws, we, chrom_len))
            for es, ee, ealt in widened_ops:
                if ee <= ws or es >= we:
                    continue
                ov_s = max(ws, es)
                ov_e = min(we, ee)
                buf[ov_s - ws : ov_e - ws] = ealt[ov_s - es : ov_e - es]
            seq = "".join(buf)[:seq_len]
        else:
            touching = _local_meeting(ws, we)
            if not touching:
                seq = _fetch_ref_padded(chrom, ws, we, chrom_len)
            else:
                local_del_pad = sum(max(0, e - s - len(alt)) for s, e, alt in touching)
                fetch_s = min(ws - local_del_pad - 4, min(op[0] for op in touching))
                fetch_e = max(we + local_del_pad + 4, max(op[1] for op in touching))
                ref = _fetch_ref_padded(chrom, fetch_s, fetch_e, chrom_len)

                chunks: list[str] = []
                cur_ref = fetch_s
                for s, e, alt in touching:
                    if s > cur_ref:
                        chunks.append(ref[cur_ref - fetch_s : s - fetch_s])
                    chunks.append(alt)
                    cur_ref = e
                if fetch_e > cur_ref:
                    chunks.append(ref[cur_ref - fetch_s : fetch_e - fetch_s])
                spliced = "".join(chunks)

                # Exact pymisha anchor shift rule (see pymisha._gpu_edit.perturb):
                # an edit straddling anchor `a` counts only for its portion before `a`,
                # so equal-length edits (implant/shuffle/revcomp) produce zero shift.
                if anchor == "right":
                    anc_pos = we
                elif anchor == "center":
                    anc_pos = ws + (seq_len // 2)
                else:
                    anc_pos = ws

                shift = 0
                for s, e, alt in touching:
                    if s >= anc_pos:
                        continue
                    m = len(alt)
                    if e <= anc_pos:
                        shift += m - (e - s)
                    else:
                        shift -= max(0, anc_pos - s - m)

                sl_s = (ws + shift) - fetch_s
                sl_e = sl_s + seq_len
                left_pad = max(0, -sl_s)
                right_pad = max(0, sl_e - len(spliced))
                core = spliced[max(0, sl_s) : min(len(spliced), sl_e)]
                seq = (("N" * left_pad) + core + ("N" * right_pad))[:seq_len]

        raw_b = np.frombuffer(seq.encode("ascii", errors="replace"), dtype=np.uint8)
        batch[bi] = _OHE_LUT[np.minimum(raw_b, 127)].T
    return batch


def run_predict_2d_vplot(
    rec: dict[str, Any],
    x_ohe: np.ndarray,
    *,
    bias_free: bool = False,
    scale: str = "expected",
    include_midpoints: bool = False,
) -> tuple[np.ndarray, np.ndarray, np.ndarray | None]:
    """Run 2D fragment prediction on ``x_ohe`` of shape ``(B, 4, seq_len)``.

    Returns ``(left, right, midpoints)`` where each non-None array has shape
    ``(B, n_len_bins, out_window)`` (float32).
    """
    runner = rec["runner"]
    pred_fn, is_raw_model = _resolve_predict_2d_fn(runner)
    if pred_fn is None:
        raise ValueError(f"Model '{rec['alias']}' does not support 2D fragment predictions (predict_2d_vplot).")

    if not bias_free and getattr(runner, "_requires_bias_center", False):
        raise ValueError(
            "Legacy batch-centered CutHeadV4 checkpoint requires a calibrated bias_center float "
            "(or enable bias_free=True) for 2D V-plot predictions."
        )

    params = inspect.signature(pred_fn).parameters
    has_var_kw = any(p.kind == inspect.Parameter.VAR_KEYWORD for p in params.values())
    if bias_free and "bias_free" not in params and not has_var_kw:
        raise ValueError("Loaded model's predict_2d_vplot does not support bias_free=True.")

    kwargs: dict[str, Any] = {}
    if "cond" in params or has_var_kw:
        kwargs["cond"] = int(rec.get("cond", 0))
    elif "c" in params:
        kwargs["c"] = int(rec.get("cond", 0))
    if "rc_average" in params or has_var_kw:
        kwargs["rc_average"] = bool(rec.get("rc_average", True))
    if "bias_free" in params or has_var_kw:
        kwargs["bias_free"] = bool(bias_free)
    if "scale" in params or has_var_kw:
        kwargs["scale"] = "prob" if str(scale).lower() == "prob" else "expected"
    if "include_midpoints" in params or has_var_kw:
        kwargs["include_midpoints"] = bool(include_midpoints)
    if "reduce" in params:
        kwargs["reduce"] = "none"
    if "batch_size" in params or has_var_kw:
        kwargs["batch_size"] = max(1, int(rec.get("batch_size", DEFAULT_MODEL_BATCH_SIZE)))

    fixed_bm = getattr(runner, "_fixed_bias_mean", None)
    if (not bias_free) and (fixed_bm is not None) and ("fixed_bias_mean" in params or has_var_kw):
        kwargs["fixed_bias_mean"] = float(fixed_bm)
    inner = getattr(runner, "model", None)
    bias_mod = getattr(inner, "mnase_bias", None)
    patch_bias = (
        (not bias_free)
        and (fixed_bm is not None)
        and (bias_mod is not None)
        and (getattr(bias_mod, "center_mode", None) == "batch")
        and hasattr(bias_mod, "_raw")
    )
    had_own_fwd = False
    orig_fwd: Any = None
    if patch_bias:
        had_own_fwd = "forward" in getattr(bias_mod, "__dict__", {})
        orig_fwd = bias_mod.__dict__.get("forward") if had_own_fwd else None
        bm_val = float(fixed_bm)

        def _frozen_bias_forward(x_b: Any) -> tuple[Any, Any]:
            lbL = bias_mod._raw(x_b)
            lbR = bias_mod._raw(x_b.flip(dims=(1, 2))).flip(dims=(1,))
            return lbL - bm_val, lbR - bm_val

        bias_mod.forward = _frozen_bias_forward

    prev_fp = getattr(runner, "n_forward_passes", None)
    prev_ws = getattr(runner, "n_windows_scored", None)
    try:
        use_torch_wrap = False
        torch_mod: Any = None
        if is_raw_model and inner is not None:
            try:
                import torch as _torch

                if isinstance(inner, _torch.nn.Module):
                    use_torch_wrap = True
                    torch_mod = _torch
            except Exception:
                use_torch_wrap = False
        if use_torch_wrap and torch_mod is not None:
            import contextlib

            dev = getattr(runner, "device", None)
            if dev is None:
                first_param = next(inner.parameters(), None)
                dev = first_param.device if first_param is not None else "cpu"
            x_in: Any = torch_mod.as_tensor(x_ohe, dtype=torch_mod.float32, device=dev) if isinstance(x_ohe, np.ndarray) else x_ohe
            ac_fn = getattr(runner, "_autocast_ctx", None)
            ac_ctx = ac_fn() if callable(ac_fn) else contextlib.nullcontext()
            with torch_mod.inference_mode(), ac_ctx:
                res = pred_fn(x_in, **kwargs)
        else:
            res = pred_fn(x_ohe, **kwargs)
    finally:
        if patch_bias:
            if had_own_fwd:
                bias_mod.forward = orig_fwd
            else:
                bias_mod.__dict__.pop("forward", None)
    if not isinstance(res, dict) or "left" not in res or "right" not in res:
        raise RuntimeError(f"predict_2d_vplot on '{rec['alias']}' did not return 'left'/'right' arrays.")

    def _norm_3d(arr: Any) -> np.ndarray:
        if hasattr(arr, "detach") and hasattr(arr, "cpu") and hasattr(arr, "numpy"):
            t = arr.detach()
            if hasattr(t, "float") and "bfloat16" in str(getattr(t, "dtype", "")):
                t = t.float()
            arr = t.cpu().numpy()
        a = np.asarray(arr, dtype=np.float32)
        if a.ndim == 2:
            a = a[None, :, :]
        return a

    left = _norm_3d(res["left"])
    right = _norm_3d(res["right"])
    mid = _norm_3d(res["midpoints"]) if (include_midpoints and res.get("midpoints") is not None) else None

    if prev_fp is not None and getattr(runner, "n_forward_passes", None) == prev_fp:
        try:
            runner.n_forward_passes = int(prev_fp) + 1
        except Exception:
            pass
    if prev_ws is not None and getattr(runner, "n_windows_scored", None) == prev_ws:
        try:
            runner.n_windows_scored = int(prev_ws) + int(x_ohe.shape[0])
        except Exception:
            pass
    return left, right, mid


def resample_2d_vplot_grid(
    grid: np.ndarray,
    *,
    model_len_min: int,
    model_len_step: int,
    min_len: int,
    max_len: int,
    pos_bins: int,
    len_bins: int,
) -> np.ndarray:
    """Resample a stitched ``(n_model_len, span)`` 2D map into ``(len_bins, min(pos_bins, span))``.

    Conserves total predicted signal within ``[min_len, max_len)`` via exact interval-overlap
    projection on the length axis and bin-summing on the position axis. Non-finite entries in
    inactive length bins never poison active bins via ``0.0 * NaN``.
    """
    n_mlen, span = grid.shape
    if span <= 0 or n_mlen <= 0:
        return np.zeros((len_bins, pos_bins), dtype=np.float32)

    eff_pos = span if pos_bins >= span else pos_bins

    # 1. Y axis overlap matrix W of shape (len_bins, n_mlen); restrict to active source rows first
    #    so IEEE-754 (0.0 * NaN == NaN) never poisons active bins and inactive rows are skipped.
    m0 = model_len_min + np.arange(n_mlen, dtype=np.float64) * float(model_len_step)
    m1 = m0 + float(model_len_step)
    d_edges = np.linspace(float(min_len), float(max_len), len_bins + 1, dtype=np.float64)
    d0 = d_edges[:-1, None]
    d1 = d_edges[1:, None]
    ov = np.maximum(0.0, np.minimum(m1[None, :], d1) - np.maximum(m0[None, :], d0))
    W = (ov / float(max(1, model_len_step))).astype(np.float32)
    active = W.sum(axis=0) > 0
    if not np.any(active):
        return np.zeros((len_bins, eff_pos), dtype=np.float32)

    grid_act = np.nan_to_num(
        np.asarray(grid[active, :], dtype=np.float32),
        nan=0.0,
        posinf=0.0,
        neginf=0.0,
    )

    # 2. X axis: span -> eff_pos
    if pos_bins >= span:
        g_x = grid_act
    else:
        px = np.floor(np.arange(span, dtype=np.float64) * (eff_pos / float(span))).astype(np.int64)
        px = np.clip(px, 0, eff_pos - 1)
        # px is non-decreasing and hits every bin (eff_pos < span), so each bin is one run.
        starts = np.searchsorted(px, np.arange(eff_pos))
        g_x = np.add.reduceat(grid_act, starts, axis=1, dtype=np.float64).astype(np.float32)

    return W[:, active] @ g_x
