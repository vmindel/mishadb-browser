"""PSSM / PWM motif library, parsers (IUPAC, JASPAR, MEME, HOMER, matrix), and calibration."""

from __future__ import annotations

import math
import re
import tempfile
from pathlib import Path
from typing import Any

import numpy as np
import pandas as pd
import pymisha as pm


IUPAC_PROBS: dict[str, tuple[float, float, float, float]] = {
    "A": (0.97, 0.01, 0.01, 0.01),
    "C": (0.01, 0.97, 0.01, 0.01),
    "G": (0.01, 0.01, 0.97, 0.01),
    "T": (0.01, 0.01, 0.01, 0.97),
    "U": (0.01, 0.01, 0.01, 0.97),
    "R": (0.49, 0.01, 0.49, 0.01),  # A/G
    "Y": (0.01, 0.49, 0.01, 0.49),  # C/T
    "S": (0.01, 0.49, 0.49, 0.01),  # G/C
    "W": (0.49, 0.01, 0.01, 0.49),  # A/T
    "K": (0.01, 0.01, 0.49, 0.49),  # G/T
    "M": (0.49, 0.49, 0.01, 0.01),  # A/C
    "B": (0.01, 0.33, 0.33, 0.33),  # C/G/T
    "D": (0.33, 0.01, 0.33, 0.33),  # A/G/T
    "H": (0.33, 0.33, 0.01, 0.33),  # A/C/T
    "V": (0.33, 0.33, 0.33, 0.01),  # A/C/G
    "N": (0.25, 0.25, 0.25, 0.25),
}

BASES = ("A", "C", "G", "T")

# Canonical starter motifs (A, C, G, T probabilities)
CTCF_MATRIX = [
    [0.09, 0.29, 0.47, 0.15],
    [0.10, 0.49, 0.13, 0.28],
    [0.05, 0.87, 0.03, 0.05],
    [0.18, 0.65, 0.08, 0.09],
    [0.04, 0.88, 0.05, 0.03],
    [0.03, 0.04, 0.90, 0.03],
    [0.19, 0.48, 0.14, 0.19],
    [0.14, 0.09, 0.56, 0.21],
    [0.03, 0.02, 0.93, 0.02],
    [0.02, 0.03, 0.93, 0.02],
    [0.64, 0.04, 0.27, 0.05],
    [0.08, 0.05, 0.82, 0.05],
    [0.05, 0.04, 0.88, 0.03],
    [0.03, 0.88, 0.03, 0.06],
    [0.68, 0.12, 0.14, 0.06],
    [0.05, 0.04, 0.87, 0.04],
    [0.12, 0.18, 0.55, 0.15],
    [0.24, 0.38, 0.18, 0.20],
    [0.18, 0.44, 0.19, 0.19],
]

KLF_MATRIX = [
    [0.06, 0.08, 0.80, 0.06],
    [0.04, 0.03, 0.90, 0.03],
    [0.05, 0.04, 0.88, 0.03],
    [0.08, 0.52, 0.08, 0.32],
    [0.03, 0.03, 0.91, 0.03],
    [0.05, 0.05, 0.48, 0.42],
    [0.04, 0.04, 0.89, 0.03],
    [0.06, 0.06, 0.82, 0.06],
    [0.14, 0.18, 0.54, 0.14],
]

HAND1_TCF3_MATRIX = [
    [0.12, 0.62, 0.14, 0.12],
    [0.04, 0.88, 0.04, 0.04],
    [0.36, 0.04, 0.56, 0.04],
    [0.04, 0.06, 0.06, 0.84],
    [0.04, 0.88, 0.04, 0.04],
    [0.04, 0.04, 0.04, 0.88],
    [0.04, 0.04, 0.88, 0.04],
    [0.16, 0.22, 0.46, 0.16],
]

HOXA11_MATRIX = [
    [0.12, 0.14, 0.58, 0.16],
    [0.05, 0.05, 0.05, 0.85],
    [0.04, 0.84, 0.06, 0.06],
    [0.04, 0.04, 0.86, 0.06],
    [0.04, 0.04, 0.04, 0.88],
    [0.88, 0.04, 0.04, 0.04],
    [0.86, 0.04, 0.06, 0.04],
    [0.82, 0.06, 0.06, 0.06],
]

BUILTIN_MOTIFS: list[dict[str, Any]] = [
    {"id": "HAND1_TCF3", "name": "HAND1::TCF3 (bHLH)", "matrix": HAND1_TCF3_MATRIX, "source": "builtin"},
    {"id": "Ebox_CAGCTG", "name": "E-box (CAGCTG)", "iupac": "CAGCTG", "source": "builtin"},
    {"id": "TCF3_E2A", "name": "TCF3 / E2A (GCAGGTGK)", "iupac": "GCAGGTGK", "source": "builtin"},
    {"id": "HOXA11", "name": "HOXA11 (GTCGTAAA)", "matrix": HOXA11_MATRIX, "source": "builtin"},
    {"id": "KLF_SP", "name": "KLF / SP (GGGYGKGGG)", "matrix": KLF_MATRIX, "source": "builtin"},
    {"id": "CTCF", "name": "CTCF (MA0139)", "matrix": CTCF_MATRIX, "source": "builtin"},
    {"id": "SOX2", "name": "SOX2 (CCATTGTT)", "iupac": "CCATTGTT", "source": "builtin"},
    {"id": "POU5F1_OCT4", "name": "OCT4 / POU5F1 (ATGCAAAT)", "iupac": "ATGCAAAT", "source": "builtin"},
    {"id": "AP1", "name": "AP-1 (TGACTCA)", "iupac": "TGACTCA", "source": "builtin"},
]


def normalize_pssm_df(df: pd.DataFrame) -> pd.DataFrame:
    """Validate and row-normalize an A/C/G/T probability matrix DataFrame."""
    cols = {str(c).strip().upper(): c for c in df.columns}
    if all(b in cols for b in BASES):
        mat = df[[cols["A"], cols["C"], cols["G"], cols["T"]]].to_numpy(dtype=np.float64)
    elif df.shape[1] == 4:
        mat = df.to_numpy(dtype=np.float64)
    else:
        raise ValueError("PSSM matrix must have 4 columns (A, C, G, T).")

    if mat.ndim != 2 or mat.shape[0] < 3:
        raise ValueError("PSSM must have at least 3 positions.")
    if mat.shape[0] > 60:
        raise ValueError("PSSM length exceeds maximum supported width (60 bp).")
    if not np.all(np.isfinite(mat)) or np.any(mat < 0):
        raise ValueError("PSSM probabilities/counts must be non-negative finite numbers.")

    row_sums = mat.sum(axis=1, keepdims=True)
    if not np.all(np.isfinite(row_sums)) or np.any(row_sums <= 0):
        raise ValueError("Every PSSM row must have a finite positive sum.")
    mat = mat / row_sums
    return pd.DataFrame(mat, columns=list(BASES))


def iupac_to_pssm(seq: str) -> pd.DataFrame:
    cleaned = re.sub(r"\s+", "", seq.upper())
    if len(cleaned) < 3:
        raise ValueError("IUPAC motif must be at least 3 bases long.")
    if len(cleaned) > 60:
        raise ValueError("IUPAC motif cannot exceed 60 bases.")
    rows = []
    for ch in cleaned:
        if ch not in IUPAC_PROBS:
            raise ValueError(f"Unsupported IUPAC base '{ch}'. Use A,C,G,T,R,Y,S,W,K,M,B,D,H,V,N.")
        rows.append(IUPAC_PROBS[ch])
    return pd.DataFrame(rows, columns=list(BASES))


def pssm_consensus(df: pd.DataFrame) -> str:
    mat = df[["A", "C", "G", "T"]].to_numpy(dtype=np.float64)
    out = []
    for row in mat:
        # Pick IUPAC code for readable consensus
        top = np.argsort(row)[::-1]
        if row[top[0]] >= 0.55:
            out.append(BASES[top[0]])
        elif row[top[0]] + row[top[1]] >= 0.78:
            pair = frozenset((BASES[top[0]], BASES[top[1]]))
            code = {
                frozenset(("A", "G")): "R",
                frozenset(("C", "T")): "Y",
                frozenset(("G", "C")): "S",
                frozenset(("A", "T")): "W",
                frozenset(("G", "T")): "K",
                frozenset(("A", "C")): "M",
            }.get(pair, "N")
            out.append(code)
        else:
            out.append("N")
    return "".join(out)


def _validate_prior(prior: float) -> float:
    p_val = float(prior)
    if not math.isfinite(p_val) or not (0.0 < p_val < 0.5):
        raise ValueError(f"PSSM prior must be finite and satisfy 0 < prior < 0.5 (got {prior!r}).")
    return p_val


def calibrate_pssm(df: pd.DataFrame, prior: float = 0.01) -> tuple[float, float]:
    """Compute exact (min_score, max_score) using pymisha's gseq_pwm on extreme sequences."""
    p_val = _validate_prior(prior)
    mat = df[["A", "C", "G", "T"]].to_numpy(dtype=np.float64)
    best_seq = "".join(BASES[int(np.argmax(row))] for row in mat)
    worst_seq = "".join(BASES[int(np.argmin(row))] for row in mat)
    scores = pm.gseq_pwm(
        [worst_seq, best_seq],
        df,
        mode="max",
        prior=p_val,
        bidirect=False,
        strand=1,
        extend=False,
    )
    arr = np.asarray(scores, dtype=np.float64).ravel()
    return float(arr[0]), float(arr[1])


def parse_matrix_text(text: str) -> pd.DataFrame:
    """Parse pasted TSV/CSV/whitespace 4-column A/C/G/T matrix."""
    lines = [ln.strip() for ln in text.strip().splitlines() if ln.strip() and not ln.strip().startswith("#")]
    if not lines:
        raise ValueError("Empty matrix input.")

    def _is_float(tok: str) -> bool:
        try:
            float(tok)
            return True
        except ValueError:
            return False

    # Skip header line if any token is non-numeric (avoiding false positives on scientific notation like 1e-2).
    first_tokens = [t for t in re.split(r"[\s,;]+", lines[0].strip()) if t]
    start_idx = 0
    header_cols: list[str] | None = None
    if not all(_is_float(tok) for tok in first_tokens):
        up = [t.upper() for t in first_tokens]
        if all(b in up for b in BASES):
            header_cols = up
        start_idx = 1

    rows = []
    for ln in lines[start_idx:]:
        toks = [t for t in re.split(r"[\s,;]+", ln.strip()) if t]
        if header_cols is None:
            # Handle optional leading position index column (5 cols -> drop first)
            if len(toks) == 5:
                toks = toks[1:]
            if len(toks) != 4:
                raise ValueError(f"Expected 4 numeric columns per row, got: {ln}")
            rows.append([float(toks[i]) for i in range(4)])
        else:
            if len(toks) == len(header_cols) + 1:
                try:
                    int(toks[0])
                except ValueError as exc:
                    raise ValueError(
                        f"Row column count ({len(toks)}) does not match header ({len(header_cols)}): {ln}"
                    ) from exc
                toks = toks[1:]
            if len(toks) != len(header_cols):
                raise ValueError(
                    f"Expected {len(header_cols)} numeric columns matching header, got {len(toks)}: {ln}"
                )
            idx_map = {h: i for i, h in enumerate(header_cols)}
            rows.append([float(toks[idx_map[b]]) for b in BASES])

    return normalize_pssm_df(pd.DataFrame(rows, columns=list(BASES)))


def parse_motif_file_text(text: str, fmt: str = "auto") -> dict[str, pd.DataFrame]:
    """Parse JASPAR, MEME, or HOMER motif file text using pymisha's built-in readers."""
    fmt_l = fmt.lower().strip()
    if fmt_l == "auto":
        stripped = text.lstrip()
        first_line = stripped.splitlines()[0] if stripped else ""
        if "MEME version" in text or "letter-probability matrix" in text:
            fmt_l = "meme"
        elif stripped.startswith(">") and "\t" in first_line:
            fmt_l = "homer"
        elif stripped.startswith(">"):
            fmt_l = "jaspar"
        else:
            fmt_l = "matrix"

    if fmt_l == "matrix":
        return {"custom_motif": parse_matrix_text(text)}
    if fmt_l not in ("jaspar", "meme", "homer"):
        raise ValueError(f"Unsupported motif format: {fmt}")

    with tempfile.NamedTemporaryFile("w", suffix=f".{fmt_l}", delete=True) as tf:
        tf.write(text)
        tf.flush()
        if fmt_l == "jaspar":
            raw = pm.gseq_read_jaspar(tf.name)
        elif fmt_l == "meme":
            raw = pm.gseq_read_meme(tf.name)
        else:
            raw = pm.gseq_read_homer(tf.name)

    if not raw:
        raise ValueError(f"No motifs found when parsing as {fmt_l.upper()}.")

    out: dict[str, pd.DataFrame] = {}
    for mid, df in raw.items():
        out[str(mid)] = normalize_pssm_df(df)
    return out


def make_pssm_record(
    pssm_id: str,
    name: str,
    df: pd.DataFrame,
    source: str = "custom",
    prior: float = 0.01,
) -> dict[str, Any]:
    p_val = _validate_prior(prior)
    norm_df = normalize_pssm_df(df)
    min_sc, max_sc = calibrate_pssm(norm_df, prior=p_val)
    return {
        "id": pssm_id,
        "name": name,
        "source": source,
        "length": int(len(norm_df)),
        "consensus": pssm_consensus(norm_df),
        "prior": p_val,
        "min_score": min_sc,
        "max_score": max_sc,
        "matrix": norm_df[["A", "C", "G", "T"]].round(5).values.tolist(),
        "_df": norm_df,
    }


def serialize_pssm(rec: dict[str, Any]) -> dict[str, Any]:
    return {k: v for k, v in rec.items() if not k.startswith("_")}


def load_builtin_pssms(prior: float = 0.01) -> dict[str, dict[str, Any]]:
    store: dict[str, dict[str, Any]] = {}
    for m in BUILTIN_MOTIFS:
        if "matrix" in m:
            df = pd.DataFrame(m["matrix"], columns=list(BASES))
        else:
            df = iupac_to_pssm(m["iupac"])
        store[m["id"]] = make_pssm_record(
            pssm_id=m["id"],
            name=m["name"],
            df=df,
            source=m["source"],
            prior=prior,
        )
    return store


def load_db_pssms(db_path: Path, prior: float = 0.01) -> dict[str, dict[str, Any]]:
    """Auto-load any JASPAR / MEME / HOMER motif files placed in <GROOT>/pssms/."""
    pssm_dir = db_path / "pssms"
    if not pssm_dir.is_dir():
        return {}
    found: dict[str, dict[str, Any]] = {}
    for p in sorted(pssm_dir.iterdir()):
        if not p.is_file() or p.name.startswith("."):
            continue
        ext = p.suffix.lower()
        fmt = {".jaspar": "jaspar", ".pfm": "jaspar", ".meme": "meme", ".motif": "homer", ".homer": "homer"}.get(ext)
        if not fmt:
            continue
        try:
            parsed = parse_motif_file_text(p.read_text(), fmt=fmt)
            for mid, df in parsed.items():
                key = f"db_{p.stem}_{mid}" if len(parsed) > 1 else f"db_{mid}"
                clean_key = re.sub(r"[^A-Za-z0-9_.-]+", "_", key)
                if clean_key in found:
                    clean_key = re.sub(r"[^A-Za-z0-9_.-]+", "_", f"db_{p.stem}_{mid}")
                if clean_key in found:
                    base_key = clean_key
                    k_idx = 2
                    while f"{base_key}_{k_idx}" in found:
                        k_idx += 1
                    clean_key = f"{base_key}_{k_idx}"
                found[clean_key] = make_pssm_record(
                    pssm_id=clean_key,
                    name=f"{mid} ({p.name})",
                    df=df,
                    source="db",
                    prior=prior,
                )
        except Exception:
            continue
    return found
