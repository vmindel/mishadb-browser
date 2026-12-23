"""Shared pytest fixtures: pymisha state isolation, a synthetic test DB, optional deps."""

from __future__ import annotations

import contextlib
import importlib.util
from pathlib import Path

import pytest

# ---------------------------------------------------------------------------
# Optional dependencies: torch and pymisha_nn are not part of the ``dev`` extra
# ---------------------------------------------------------------------------

# These modules import torch at module level, so they cannot even be collected without it.
_TORCH_MODULES = ["test_alphagenome_browser.py", "test_hic_tracks.py"]
# Tests that need an optional package inside the test body, as (module, test) pairs.
_NEEDS = {
    "torch": {("test_audit_regressions.py", "test_h11_m17_m18_models_contracts")},
    "pymisha_nn": {
        ("test_alphagenome_browser.py", "test_browser_alphagenome_lifecycle_and_edits"),
        ("test_hic_tracks.py", "test_misha_2d_and_alphagenome_hic_api"),
    },
}

_HAS_TORCH = importlib.util.find_spec("torch") is not None
collect_ignore = [] if _HAS_TORCH else list(_TORCH_MODULES)


def pytest_report_header(config):
    if not _HAS_TORCH:
        return f"torch not installed: not collecting {', '.join(_TORCH_MODULES)}"
    return None


def pytest_collection_modifyitems(config, items):
    for package, tests in _NEEDS.items():
        if importlib.util.find_spec(package) is not None:
            continue
        skip = pytest.mark.skip(reason=f"{package} is not installed")
        for item in items:
            if (item.path.name, item.name) in tests:
                item.add_marker(skip)


# ---------------------------------------------------------------------------
# pymisha global state
# ---------------------------------------------------------------------------


def _current_root(pm) -> str | None:
    # pymisha has no public getter for the connected root; _GROOT is what gsetroot() sets.
    raw = getattr(pm._shared, "_GROOT", None)
    return str(raw) if raw and Path(str(raw)).exists() else None


@contextlib.contextmanager
def _preserved_pymisha_state():
    """Put pymisha's global root and CONFIG back the way they were on exit."""
    import pymisha as pm

    prev_root = _current_root(pm)
    prev_config = dict(pm.CONFIG)
    try:
        yield
    finally:
        if prev_root is None:
            pm.gdb_unload()
        elif _current_root(pm) != prev_root:
            pm.gsetroot(prev_root)
        pm.CONFIG.clear()
        pm.CONFIG.update(prev_config)


@pytest.fixture(scope="module")
def pymisha_sandbox():
    """For module-scoped fixtures that connect a DB: undo it when the module is done."""
    with _preserved_pymisha_state():
        yield


@pytest.fixture(autouse=True)
def _isolate_pymisha_state():
    """Save and restore global pymisha root, multitasking flag, and vtrack cache."""
    try:
        import pymisha as pm
    except ImportError:
        yield
        return

    had_multitasking = "multitasking" in pm.CONFIG
    prev_multitasking = pm.CONFIG.get("multitasking")
    prev_root = _current_root(pm)

    try:
        yield
    finally:
        cache_clear = getattr(pm, "gvtrack_cache_clear", None)
        if callable(cache_clear):
            try:
                cache_clear()
            except Exception:
                pass

        if had_multitasking:
            pm.CONFIG["multitasking"] = prev_multitasking
        elif "multitasking" in pm.CONFIG:
            try:
                del pm.CONFIG["multitasking"]
            except Exception:
                pass

        if prev_root is not None and Path(prev_root).exists():
            try:
                if _current_root(pm) != prev_root:
                    pm.gsetroot(prev_root)
                if callable(cache_clear):
                    cache_clear()
            except Exception:
                pass


# ---------------------------------------------------------------------------
# Synthetic Misha DB
# ---------------------------------------------------------------------------

# chr1 is long enough for the loci and window sizes test_api.py queries (up to 4 Mb).
_SYNTH_CHROMS = {"chr1": 4_000_000, "chr2": 500_000, "chr3": 200_000}
_SYNTH_BIN = 20


def _build_synthetic_genome(db_dir: Path) -> Path:
    """Create a small random-sequence DB with signal tracks, genes, cytobands and cCREs."""
    import numpy as np
    import pandas as pd
    import pymisha as pm

    rng = np.random.default_rng(20240101)
    bases = np.frombuffer(b"ACGT", dtype=np.uint8)
    fasta = db_dir.parent / "synthetic.fa"
    with fasta.open("wb") as fh:
        for chrom, size in _SYNTH_CHROMS.items():
            fh.write(f">{chrom}\n".encode())
            fh.write(bases[rng.integers(0, 4, size)].tobytes() + b"\n")

    pm.CONFIG["multitasking"] = False
    pm.gdb_create(str(db_dir), str(fasta))
    (db_dir / "genome_info.yaml").write_text("name: synthetic_test\n", encoding="utf-8")
    pm.gsetroot(str(db_dir))

    def frame(rows: list[tuple], columns: list[str]) -> pd.DataFrame:
        return pd.DataFrame(rows, columns=["chrom", "start", "end", *columns])

    # Dense track: every 50th bin is left uncovered so that NaN handling is exercised.
    bins = []
    for chrom, size in _SYNTH_CHROMS.items():
        starts = np.arange(0, size, _SYNTH_BIN, dtype=np.int64)
        starts = starts[(starts // _SYNTH_BIN) % 50 != 7]
        bins.append(pd.DataFrame({"chrom": chrom, "start": starts, "end": starts + _SYNTH_BIN}))
    dense_ivs = pd.concat(bins, ignore_index=True)
    pm.gtrack_create_dense(
        "signal_dense",
        "Synthetic dense signal",
        dense_ivs,
        rng.gamma(2.0, 1.0, len(dense_ivs)),
        _SYNTH_BIN,
        np.nan,
    )

    cuts = frame(
        [(c, s, s + 1) for c, size in _SYNTH_CHROMS.items() for s in range(100, size - 1, 373)], []
    )
    pm.gtrack_create_sparse(
        "cuts_sparse", "Synthetic sparse cuts", cuts, rng.integers(1, 20, len(cuts)).astype(float)
    )

    # Two transcripts per gene. Shared exons list both ids joined by ';', as real exon sets do.
    exons, tss = [], []
    for i in range(30):
        start = 120_000 * i + 50_000
        strand = 1 if i % 2 == 0 else -1
        gene, tx1, tx2 = f"Syn{i + 1}", f"NM_{i + 1}", f"XM_{i + 1}"
        for offset, tx in ((0, f"{tx1};{tx2}"), (2_000, f"{tx1};{tx2}"), (5_000, tx1), (8_000, f"{tx1};{tx2}")):
            exons.append(("chr1", start + offset, start + offset + 300, strand, tx, gene))
        tss_pos = start if strand == 1 else start + 8_299
        tss.append(("chr1", tss_pos, tss_pos + 1, strand, tx1, gene))
    pm.gintervals_save(frame(exons, ["strand", "name", "geneName"]), "exons")
    pm.gintervals_save(frame(tss, ["strand", "name", "geneName"]), "tss")

    bands = []
    for chrom, size in _SYNTH_CHROMS.items():
        width = size // 16
        for i in range(16):
            stain = ("gneg", "gpos50", "gneg", "gpos100")[i % 4]
            bands.append((chrom, i * width, size if i == 15 else (i + 1) * width, f"qA{i + 1}", stain))
    pm.gintervals_save(frame(bands, ["name", "stain"]), "cytoband")

    # Dense enough that a whole-chr1 view holds more items than are drawn individually.
    classes = ("PLS", "pELS", "dELS", "CTCF-only")
    cres = [("chr1", s, s + 200, classes[i % 4]) for i, s in enumerate(range(400, 3_999_000, 800))]
    pm.gintervals_save(frame(cres, ["class"]), "cres")
    return db_dir


@pytest.fixture(scope="session")
def synthetic_db(tmp_path_factory) -> Path:
    """Path of a synthetic DB, built once per session without leaving it connected."""
    with _preserved_pymisha_state():
        return _build_synthetic_genome(tmp_path_factory.mktemp("synthetic") / "db")
