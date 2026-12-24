"""End-to-end tests for optional ``moodspy`` region motif scanning.

Covers:
1. ``moodspy_scan.py`` & ``engine_moodspy.py`` (real ``moodspy`` scans on a synthetic DB,
   overlap removal, strand modes, backgrounds including zero-count Laplace smoothing,
   Scanner LRU cache reuse, <10 bp exact window, >MAX_MOODSPY_SPAN rejection, external
   JASPAR/MEME/HOMER/.gz collections, directory loading, motif filtering, subset &
   combined scans, promote-to-PSSM collision handling, delete, and path/symlink security).
2. REST API (``/api/meta``, ``/api/moodspy/*``) via FastAPI ``TestClient``.
3. CLI flags (``--motifs``, ``--motifs-root``, ``--moodspy-dir``, non-loopback policy).
4. Pure Node frontend tests (``moodspy.js``, ``renderer.js``, ``codegen.js``, ``sessions.js``).

Tests that actually invoke ``moodspy`` skip cleanly when ``moodspy`` is unavailable, so
security, CLI, API error-handling, and frontend tests still run in CI without ``moodspy``.
"""

from __future__ import annotations

import gzip
import json
import shutil
import subprocess
import sys
import warnings
from collections import OrderedDict
from pathlib import Path
from typing import Any

import numpy as np
import pytest
from fastapi.testclient import TestClient

from misha_browser import cli, engine_moodspy, moodspy_scan
from misha_browser.engine import MishaEngine
from misha_browser.moodspy_scan import (
    MAX_MOODSPY_SPAN,
    discover_motif_files,
    import_moodspy,
    moodspy_available,
    scan_sequence_with_moodspy,
    validate_motif_path,
)
from misha_browser.pssm import BASES, CTCF_MATRIX, KLF_MATRIX
from misha_browser.server import create_app

REPO_ROOT = Path(__file__).resolve().parent.parent
STATIC_DIR = REPO_ROOT / "misha_browser" / "static"
RENDERER_JS = STATIC_DIR / "renderer.js"

_COMPLEMENT = str.maketrans("ACGT", "TGCA")


def _revcomp(seq: str) -> str:
    return seq.upper()[::-1].translate(_COMPLEMENT)


CTCF_CONSENSUS = "".join(BASES[int(np.argmax(row))] for row in CTCF_MATRIX)
AP1_CONSENSUS = "TGACTCA"
EBOX_CONSENSUS = "CAGCTG"  # exact palindrome (RC == CAGCTG)
KLF_CONSENSUS = "".join(BASES[int(np.argmax(row))] for row in KLF_MATRIX)
KLF_RC_SITE = _revcomp(KLF_CONSENSUS)

CHR1_LEN = 5_000
CTCF_START = 500
CTCF_END = CTCF_START + len(CTCF_CONSENSUS)  # 519
AP1_START = 1_500
AP1_END = AP1_START + len(AP1_CONSENSUS)  # 1507
EBOX_START = 2_400
EBOX_END = EBOX_START + len(EBOX_CONSENSUS)  # 2406
KLF_START = 3_200
KLF_END = KLF_START + len(KLF_CONSENSUS)  # 3209


def _require_moodspy() -> Any:
    ok, _ = moodspy_available()
    if not ok:
        pytest.skip("moodspy is not available")
    return import_moodspy()


def _jaspar_block(motif_id: str, name: str | None, matrix_rows_acgt: list[list[float]]) -> str:
    header = f">{motif_id} {name}" if name else f">{motif_id}"
    counts = np.rint(np.asarray(matrix_rows_acgt, dtype=np.float64) * 100.0).astype(int)
    lines = [header]
    for bi, base in enumerate(BASES):
        vals = " ".join(f"{int(v):3d}" for v in counts[:, bi])
        lines.append(f"{base}  [ {vals} ]")
    return "\n".join(lines) + "\n"


def _iupac_prob_rows(seq: str) -> list[list[float]]:
    out: list[list[float]] = []
    for ch in seq.upper():
        row = [0.01, 0.01, 0.01, 0.01]
        row[BASES.index(ch)] = 0.97
        out.append(row)
    return out


AP1_PROB_ROWS = _iupac_prob_rows(AP1_CONSENSUS)

SAMPLE_JASPAR = (
    _jaspar_block("MA0139.1", "CTCF", CTCF_MATRIX)
    + _jaspar_block("MA0099.2", "AP1", AP1_PROB_ROWS)
)

COLLIDING_JASPAR = _jaspar_block("CTCF", None, CTCF_MATRIX)

SAMPLE_MEME = (
    "MEME version 4\n\n"
    "ALPHABET= ACGT\n\n"
    "strands: + -\n\n"
    "Background letter frequencies\n"
    "A 0.25 C 0.25 G 0.25 T 0.25\n\n"
    f"MOTIF MA0099.2 AP1\n"
    f"letter-probability matrix: alength= 4 w= {len(AP1_PROB_ROWS)} nsites= 100 E= 0\n"
    + "\n".join(" ".join(f"{v:.2f}" for v in row) for row in AP1_PROB_ROWS)
    + "\n"
)

SAMPLE_HOMER = (
    f">{KLF_CONSENSUS}\tKLF_HOMER\t6.0\n"
    + "\n".join("\t".join(f"{v:.2f}" for v in row) for row in KLF_MATRIX)
    + "\n"
)


def _build_moodspy_db(db_dir: Path) -> Path:
    """Create a tiny synthetic Misha DB with deterministic implanted TF binding sites."""
    import pymisha as pm

    seq1 = list("ACGT" * (CHR1_LEN // 4))
    assert len(seq1) == CHR1_LEN
    seq1[CTCF_START:CTCF_END] = list(CTCF_CONSENSUS)
    seq1[AP1_START:AP1_END] = list(AP1_CONSENSUS)
    seq1[EBOX_START:EBOX_END] = list(EBOX_CONSENSUS)
    seq1[KLF_START:KLF_END] = list(KLF_RC_SITE)

    seq2 = "ACGT" * 125  # 500 bp uniform background
    seq3 = "A" * 200  # 200 bp all-A sequence for zero-count subject background smoothing

    fasta = db_dir.parent / "moodspy_synth.fa"
    fasta.write_text(
        f">chr1\n{''.join(seq1)}\n>chr2\n{seq2}\n>chr3\n{seq3}\n",
        encoding="utf-8",
    )

    pm.CONFIG["multitasking"] = False
    pm.gdb_create(str(db_dir), str(fasta))
    (db_dir / "genome_info.yaml").write_text("name: moodspy_synth\n", encoding="utf-8")
    pm.gsetroot(str(db_dir))
    return db_dir


@pytest.fixture(scope="module")
def moodspy_db(tmp_path_factory, pymisha_sandbox) -> Path:
    return _build_moodspy_db(tmp_path_factory.mktemp("moodspy_db") / "db")


@pytest.fixture()
def run_cli(moodspy_db: Path, monkeypatch, capsys):
    """Run ``cli.main`` without creating an app or binding a port."""
    monkeypatch.delenv("MISHA_BROWSER_TOKEN", raising=False)
    seen: dict[str, Any] = {}

    def _fake_create_app(**kwargs: Any) -> object:
        seen.update(kwargs)
        return object()

    monkeypatch.setattr(cli, "create_app", _fake_create_app)
    monkeypatch.setattr(cli.uvicorn, "run", lambda *_a, **_k: None)

    def _run(*argv: str) -> tuple[dict[str, Any], str, str]:
        seen.clear()
        capsys.readouterr()
        cli.main([*argv])
        captured = capsys.readouterr()
        return dict(seen), captured.out, captured.err

    return _run


def _run_node(script: str, *args: str) -> str:
    node = shutil.which("node")
    if not node:
        pytest.skip("node not installed")
    res = subprocess.run(
        [node, "-e", script, *args],
        capture_output=True,
        text=True,
        timeout=30,
    )
    assert res.returncode == 0, f"STDOUT:\n{res.stdout}\nSTDERR:\n{res.stderr}"
    return res.stdout


# ---------------------------------------------------------------------------
# 1. Backend & Engine (moodspy_scan.py + engine_moodspy.py)
# ---------------------------------------------------------------------------


def test_engine_scan_browser_pssms_coordinates_overlaps_strands_and_rc(moodspy_db: Path) -> None:
    _require_moodspy()
    engine = MishaEngine(moodspy_db)
    try:
        # AP-1 is a 7-mer palindrome: min p-value under even bg is 1/4^7 ~= 6.1e-5, so use 1e-4.
        res_collapsed = engine.scan_region_moodspy(
            chrom="chr1",
            start=0,
            end=CHR1_LEN,
            pssm_ids=["AP1", "CTCF"],
            p_cutoff=1e-4,
            bg="even",
            remove_overlaps="opposite",
            strand_mode="both",
        )
        assert res_collapsed["chrom"] == "chr1"
        assert res_collapsed["start"] == 0
        assert res_collapsed["end"] == CHR1_LEN
        assert res_collapsed["span"] == CHR1_LEN
        assert res_collapsed["bg_mode"] == "even"
        assert res_collapsed["background"] == [0.25, 0.25, 0.25, 0.25]
        assert res_collapsed["remove_overlaps"] == "opposite"
        assert res_collapsed["strand_mode"] == "both"
        assert res_collapsed["n_motifs_scanned"] == 2
        assert res_collapsed["n_motifs_hit"] == 2
        assert res_collapsed["truncated"] is False

        ctcf_hits = [h for h in res_collapsed["hits"] if h["motif"] == "CTCF"]
        assert len(ctcf_hits) == 1
        ch = ctcf_hits[0]
        assert (ch["start"], ch["end"], ch["strand"]) == (CTCF_START, CTCF_END, "+")
        assert ch["seq"] == CTCF_CONSENSUS
        assert ch["match_seq"] == CTCF_CONSENSUS
        assert ch["pssm_id"] == "CTCF"
        assert ch["pvalue"] is not None and ch["pvalue"] <= 1e-4
        assert ch["score"] >= ch["threshold"]

        ap1_collapsed = [h for h in res_collapsed["hits"] if h["motif"] == "AP1"]
        assert len(ap1_collapsed) == 1
        assert (ap1_collapsed[0]["start"], ap1_collapsed[0]["end"]) == (AP1_START, AP1_END)
        assert ap1_collapsed[0]["seq"] == AP1_CONSENSUS
        assert ap1_collapsed[0]["match_seq"] == AP1_CONSENSUS

        summary_by_label = {m["label"]: m for m in res_collapsed["motifs"]}
        assert set(summary_by_label) == {"AP1", "CTCF"}
        assert summary_by_label["CTCF"]["n_hits"] == 1
        assert summary_by_label["AP1"]["n_hits"] == 1
        assert summary_by_label["CTCF"]["length"] == len(CTCF_CONSENSUS)
        assert summary_by_label["AP1"]["best_pvalue"] <= 1e-4

        # remove_overlaps="opposite" collapses the palindromic E-box (CAGCTG) +/- pair to 1 hit,
        # while remove_overlaps="none" retains both '+' and '-' hits at [EBOX_START, EBOX_END).
        res_ebox_collapsed = engine.scan_region_moodspy(
            chrom="chr1",
            start=EBOX_START - 20,
            end=EBOX_END + 20,
            pssm_ids=["Ebox_CAGCTG"],
            p_cutoff=5e-4,
            bg="even",
            remove_overlaps="opposite",
            strand_mode="both",
        )
        assert len(res_ebox_collapsed["hits"]) == 1
        assert (res_ebox_collapsed["hits"][0]["start"], res_ebox_collapsed["hits"][0]["end"]) == (
            EBOX_START,
            EBOX_END,
        )

        res_ebox_both = engine.scan_region_moodspy(
            chrom="chr1",
            start=EBOX_START - 20,
            end=EBOX_END + 20,
            pssm_ids=["Ebox_CAGCTG"],
            p_cutoff=5e-4,
            bg="even",
            remove_overlaps="none",
            strand_mode="both",
        )
        assert len(res_ebox_both["hits"]) == 2
        assert {(h["start"], h["end"], h["strand"]) for h in res_ebox_both["hits"]} == {
            (EBOX_START, EBOX_END, "+"),
            (EBOX_START, EBOX_END, "-"),
        }

        # Reverse-strand KLF site reports genomic seq and reverse-complement match_seq.
        res_klf = engine.scan_region_moodspy(
            chrom="chr1",
            start=0,
            end=CHR1_LEN,
            pssm_ids=["KLF_SP"],
            p_cutoff=1e-4,
            bg="even",
            remove_overlaps="none",
            strand_mode="both",
        )
        assert len(res_klf["hits"]) == 1
        kh = res_klf["hits"][0]
        assert (kh["start"], kh["end"], kh["strand"]) == (KLF_START, KLF_END, "-")
        assert kh["seq"] == KLF_RC_SITE
        assert kh["match_seq"] == KLF_CONSENSUS
        assert kh["pvalue"] is not None and kh["pvalue"] <= 1e-4

        # strand_mode="fwd" and "rev" filter cleanly across all three sites.
        res_fwd = engine.scan_region_moodspy(
            chrom="chr1",
            start=0,
            end=CHR1_LEN,
            pssm_ids=["AP1", "CTCF", "KLF_SP"],
            p_cutoff=1e-4,
            bg="even",
            remove_overlaps="none",
            strand_mode="fwd",
        )
        assert all(h["strand"] == "+" for h in res_fwd["hits"])
        assert {h["motif"] for h in res_fwd["hits"]} == {"AP1", "CTCF"}

        res_rev = engine.scan_region_moodspy(
            chrom="chr1",
            start=0,
            end=CHR1_LEN,
            pssm_ids=["AP1", "CTCF", "KLF_SP"],
            p_cutoff=1e-4,
            bg="even",
            remove_overlaps="none",
            strand_mode="rev",
        )
        assert all(h["strand"] == "-" for h in res_rev["hits"])
        assert {h["motif"] for h in res_rev["hits"]} == {"KLF_SP"}
    finally:
        engine.shutdown()


def test_engine_scan_backgrounds_and_zero_count_smoothing(moodspy_db: Path) -> None:
    _require_moodspy()
    engine = MishaEngine(moodspy_db)
    try:
        res_even = engine.scan_region_moodspy(
            chrom="chr1",
            start=AP1_START - 20,
            end=AP1_END + 20,
            pssm_ids=["AP1"],
            p_cutoff=1e-4,
            bg="even",
            remove_overlaps="opposite",
        )
        assert res_even["bg_mode"] == "even"
        assert res_even["background"] == [0.25, 0.25, 0.25, 0.25]
        assert len(res_even["hits"]) == 1

        res_subj = engine.scan_region_moodspy(
            chrom="chr1",
            start=0,
            end=CHR1_LEN,
            pssm_ids=["AP1"],
            p_cutoff=1e-4,
            bg="subject",
            remove_overlaps="opposite",
        )
        assert res_subj["bg_mode"] == "subject"
        assert len(res_subj["background"]) == 4
        assert abs(sum(res_subj["background"]) - 1.0) < 0.002
        assert len(res_subj["hits"]) == 1

        res_custom = engine.scan_region_moodspy(
            chrom="chr1",
            start=0,
            end=CHR1_LEN,
            pssm_ids=["AP1"],
            p_cutoff=1e-4,
            bg=[0.3, 0.2, 0.2, 0.3],
            remove_overlaps="opposite",
        )
        assert res_custom["bg_mode"] == "custom"
        assert res_custom["background"] == [0.3, 0.2, 0.2, 0.3]
        assert len(res_custom["hits"]) == 1
        assert res_custom["hits"][0]["score"] != res_even["hits"][0]["score"]

        # chr3 is 200 bp of all 'A' -> Laplace smoothing yields (201/204, 1/204, 1/204, 1/204)
        # without crashing or emitting a zero-count UserWarning from moodspy.
        # (Use strand_mode="fwd" so all-A isn't reverse-complemented to all-T against 0.0049 T bg.)
        with warnings.catch_warnings(record=True) as caught:
            warnings.simplefilter("always", UserWarning)
            res_all_a = engine.scan_region_moodspy(
                chrom="chr3",
                start=0,
                end=200,
                pssm_ids=["CTCF"],
                p_cutoff=5e-5,
                bg="subject",
                strand_mode="fwd",
            )
        assert res_all_a["bg_mode"] == "subject"
        assert res_all_a["background"] == [0.9853, 0.0049, 0.0049, 0.0049]
        assert res_all_a["total_hits"] == 0
        assert not [
            w for w in caught if issubclass(w.category, UserWarning) and "zero" in str(w.message).lower()
        ]
    finally:
        engine.shutdown()


def test_scanner_lru_cache_reuse_and_span_limits(moodspy_db: Path, monkeypatch) -> None:
    mp = _require_moodspy()
    engine = MishaEngine(moodspy_db)
    try:
        engine._moodspy_scanner_cache.clear()
        orig_scanner = mp.Scanner
        builds: list[tuple[tuple[str, ...], float]] = []

        def _counting_scanner(motifs, *args, **kwargs):
            builds.append((tuple(str(m.label) for m in motifs), float(kwargs.get("p_cutoff", -1.0))))
            return orig_scanner(motifs, *args, **kwargs)

        monkeypatch.setattr(mp, "Scanner", _counting_scanner)

        # 1st scan builds Scanner
        r1 = engine.scan_region_moodspy(
            chrom="chr1",
            start=0,
            end=CHR1_LEN,
            pssm_ids=["CTCF", "AP1"],
            p_cutoff=1e-4,
            bg="even",
        )
        # 2nd scan with identical motifs/bg/p_cutoff on a different region reuses cached Scanner
        r2 = engine.scan_region_moodspy(
            chrom="chr2",
            start=0,
            end=500,
            pssm_ids=["CTCF", "AP1"],
            p_cutoff=1e-4,
            bg="even",
        )
        assert len(builds) == 1
        assert len(engine._moodspy_scanner_cache) == 1
        assert r1["n_motifs_hit"] == 2
        assert r2["n_motifs_hit"] == 0

        # Different p_cutoff misses cache and builds a 2nd Scanner
        engine.scan_region_moodspy(
            chrom="chr1",
            start=0,
            end=CHR1_LEN,
            pssm_ids=["CTCF", "AP1"],
            p_cutoff=2e-4,
            bg="even",
        )
        assert len(builds) == 2
        assert len(engine._moodspy_scanner_cache) == 2

        # Exact <10 bp un-widened window finds AP-1 right on the 7 bp site
        r_narrow = engine.scan_region_moodspy(
            chrom="chr1",
            start=AP1_START,
            end=AP1_END,
            pssm_ids=["AP1"],
            p_cutoff=1e-4,
            bg="even",
            remove_overlaps="none",
        )
        assert (r_narrow["start"], r_narrow["end"], r_narrow["span"]) == (AP1_START, AP1_END, 7)
        assert {(h["start"], h["end"], h["strand"]) for h in r_narrow["hits"]} == {
            (AP1_START, AP1_END, "+"),
        }

        # Spans exceeding MAX_MOODSPY_SPAN are rejected with ValueError
        dummy_motif = moodspy_scan.pssm_record_to_moodspy_motif(engine._pssms["AP1"], mp)
        with pytest.raises(ValueError, match="exceeds moodspy max scan span"):
            scan_sequence_with_moodspy(
                seq_str="A" * 10,
                chrom="chr1",
                start=0,
                end=MAX_MOODSPY_SPAN + 1,
                motif_items=[
                    {
                        "motif": dummy_motif,
                        "label": "AP1",
                        "display_name": "AP-1",
                        "pssm_id": "AP1",
                        "sig": "sig_ap1",
                    }
                ],
                scanner_cache=OrderedDict(),
                scanner_cache_lock=engine._moodspy_scanner_lock,
            )
    finally:
        engine.shutdown()


def test_external_collections_formats_filter_combine_promote_delete(
    moodspy_db: Path, tmp_path: Path
) -> None:
    _require_moodspy()
    coll_dir = tmp_path / "motif_dir"
    (coll_dir / "motifs").mkdir(parents=True)
    (coll_dir / "pssms").mkdir(parents=True)

    jaspar_file = coll_dir / "pair.jaspar"
    jaspar_file.write_text(SAMPLE_JASPAR, encoding="utf-8")
    gz_file = tmp_path / "compressed.jaspar.gz"
    gz_file.write_bytes(gzip.compress(SAMPLE_JASPAR.encode("utf-8")))
    meme_file = coll_dir / "motifs" / "ap1_only.meme"
    meme_file.write_text(SAMPLE_MEME, encoding="utf-8")
    homer_file = coll_dir / "pssms" / "klf_only.motif"
    homer_file.write_text(SAMPLE_HOMER, encoding="utf-8")
    colliding_file = tmp_path / "colliding.jaspar"
    colliding_file.write_text(COLLIDING_JASPAR, encoding="utf-8")
    # Hidden and unsupported files must be ignored by directory discovery.
    (coll_dir / ".hidden.jaspar").write_text(SAMPLE_JASPAR, encoding="utf-8")
    (coll_dir / "README.md").write_text("ignore me\n", encoding="utf-8")

    engine = MishaEngine(moodspy_db, allow_runtime_motifs_load=True)
    try:
        # Single-file JASPAR & .jaspar.gz loads
        loaded_j = engine.load_motif_collection_file(jaspar_file, alias="jpair")
        assert len(loaded_j) == 1
        assert loaded_j[0]["id"] == "jpair"
        assert loaded_j[0]["n_motifs"] == 2
        assert loaded_j[0]["source"] == "file"

        loaded_gz = engine.load_motif_collection_file(gz_file, alias="jgz")
        assert len(loaded_gz) == 1
        assert loaded_gz[0]["id"] == "jgz"
        assert loaded_gz[0]["n_motifs"] == 2

        # Directory load picks up top-level + motifs/ + pssms/ and ignores hidden/non-motif files
        loaded_dir = engine.load_motif_collection_file(coll_dir)
        loaded_names = {c["name"] for c in loaded_dir}
        assert loaded_names == {"pair", "ap1_only", "klf_only"}
        homer_cid = next(c["id"] for c in loaded_dir if c["name"] == "klf_only")
        meme_cid = next(c["id"] for c in loaded_dir if c["name"] == "ap1_only")

        # Text import with auto and explicit formats
        imp_auto = engine.import_motif_collection_text(
            content=SAMPLE_JASPAR,
            name="auto_jaspar",
            filename="auto_jaspar.jaspar",
            fmt="auto",
        )
        assert imp_auto["source"] == "upload"
        assert imp_auto["path"] is None
        assert imp_auto["n_motifs"] == 2

        imp_meme = engine.import_motif_collection_text(
            content=SAMPLE_MEME,
            name="exp_meme",
            filename="exp_meme.meme",
            fmt="meme",
        )
        assert imp_meme["n_motifs"] == 1

        imp_homer = engine.import_motif_collection_text(
            content=SAMPLE_HOMER,
            name="exp_homer",
            filename="exp_homer.motif",
            fmt="homer",
        )
        assert imp_homer["n_motifs"] == 1

        # list_collection_motifs query filtering
        all_list = engine.list_collection_motifs("jpair")
        assert all_list["total"] == 2
        filt_ctcf = engine.list_collection_motifs("jpair", query="ctcf")
        assert filt_ctcf["total"] == 1
        assert filt_ctcf["motifs"][0]["label"] == "MA0139.1_CTCF"
        filt_cons = engine.list_collection_motifs("jpair", query=AP1_CONSENSUS.lower())
        assert filt_cons["total"] == 1
        assert filt_cons["motifs"][0]["label"] == "MA0099.2_AP1"

        # Scan entire external collection (motif_labels=None)
        res_all = engine.scan_region_moodspy(
            chrom="chr1",
            start=0,
            end=CHR1_LEN,
            collection_id="jgz",
            motif_labels=None,
            p_cutoff=1e-4,
            bg="even",
            remove_overlaps="opposite",
        )
        assert res_all["n_motifs_scanned"] == 2
        assert {h["motif"] for h in res_all["hits"]} == {"MA0139.1_CTCF", "MA0099.2_AP1"}
        assert all(h["pssm_id"] is None for h in res_all["hits"])

        # Scan selected subset of external collection
        res_sub = engine.scan_region_moodspy(
            chrom="chr1",
            start=0,
            end=CHR1_LEN,
            collection_id="jpair",
            motif_labels=["MA0099.2_AP1"],
            p_cutoff=1e-4,
            bg="even",
            remove_overlaps="opposite",
        )
        assert res_sub["n_motifs_scanned"] == 1
        assert [h["motif"] for h in res_sub["hits"]] == ["MA0099.2_AP1"]
        assert (res_sub["hits"][0]["start"], res_sub["hits"][0]["end"]) == (AP1_START, AP1_END)

        # Combined browser pssm_ids + external collection_id (HOMER KLF + MEME AP1)
        res_comb = engine.scan_region_moodspy(
            chrom="chr1",
            start=0,
            end=CHR1_LEN,
            pssm_ids=["CTCF"],
            collection_id=homer_cid,
            motif_labels=["KLF_HOMER"],
            p_cutoff=1e-4,
            bg="even",
            remove_overlaps="opposite",
        )
        assert res_comb["n_motifs_scanned"] == 2
        by_motif = {h["motif"]: h for h in res_comb["hits"]}
        assert set(by_motif) == {"CTCF", "KLF_HOMER"}
        assert by_motif["CTCF"]["pssm_id"] == "CTCF"
        assert by_motif["KLF_HOMER"]["pssm_id"] is None
        assert (by_motif["KLF_HOMER"]["start"], by_motif["KLF_HOMER"]["end"], by_motif["KLF_HOMER"]["strand"]) == (
            KLF_START,
            KLF_END,
            "-",
        )

        # Sanity scan on loaded MEME collection too
        res_meme = engine.scan_region_moodspy(
            chrom="chr1",
            start=0,
            end=CHR1_LEN,
            collection_id=meme_cid,
            p_cutoff=1e-4,
            bg="even",
            remove_overlaps="opposite",
        )
        assert len(res_meme["hits"]) == 1
        assert (res_meme["hits"][0]["start"], res_meme["hits"][0]["end"]) == (AP1_START, AP1_END)

        # Colliding label between browser PSSM 'CTCF' and collection motif 'CTCF' deduplicates cleanly
        engine.load_motif_collection_file(colliding_file, alias="col_ctcf")
        res_dup = engine.scan_region_moodspy(
            chrom="chr1",
            start=CTCF_START - 10,
            end=CTCF_END + 10,
            pssm_ids=["CTCF"],
            collection_id="col_ctcf",
            p_cutoff=1e-4,
            bg="even",
            remove_overlaps="none",
        )
        assert res_dup["n_motifs_scanned"] == 2
        assert {h["motif"] for h in res_dup["hits"]} == {"CTCF", "CTCF.1"}

        # Promote creates custom PSSM, reuses custom ID on repeat, and avoids overwriting builtin 'CTCF'
        p1 = engine.promote_collection_motif_to_pssm("jpair", "MA0139.1_CTCF")
        p1_again = engine.promote_collection_motif_to_pssm("jpair", "MA0139.1_CTCF")
        assert p1["id"] == "MA0139_1_CTCF"
        assert p1["source"] == "custom"
        assert p1_again["id"] == p1["id"]

        p_builtin_clash = engine.promote_collection_motif_to_pssm("col_ctcf", "CTCF")
        p_builtin_clash_again = engine.promote_collection_motif_to_pssm("col_ctcf", "CTCF")
        assert p_builtin_clash["id"] == "CTCF_2"
        assert p_builtin_clash["source"] == "custom"
        assert p_builtin_clash_again["id"] == "CTCF_2"
        assert engine._pssms["CTCF"]["source"] == "builtin"

        # Delete and missing collection / motif KeyErrors
        assert engine.delete_motif_collection("jpair") is True
        assert engine.delete_motif_collection("jpair") is False
        with pytest.raises(KeyError):
            engine.list_collection_motifs("jpair")
        with pytest.raises(KeyError):
            engine.promote_collection_motif_to_pssm("jpair", "MA0139.1_CTCF")
        with pytest.raises(KeyError):
            engine.promote_collection_motif_to_pssm("jgz", "NO_SUCH_MOTIF")
        with pytest.raises(KeyError):
            engine.scan_region_moodspy(
                chrom="chr1",
                start=0,
                end=100,
                collection_id="missing_col",
            )
    finally:
        engine.shutdown()


def test_motif_path_security_symlink_escape_and_upload_policy(
    moodspy_db: Path, tmp_path: Path
) -> None:
    allowed = tmp_path / "allowed"
    outside = tmp_path / "outside"
    allowed.mkdir()
    outside.mkdir()

    ok_file = allowed / "ok.jaspar"
    ok_file.write_text(SAMPLE_JASPAR, encoding="utf-8")
    secret_file = outside / "secret.jaspar"
    secret_file.write_text(SAMPLE_JASPAR, encoding="utf-8")
    escape_link = allowed / "escape.jaspar"
    escape_link.symlink_to(secret_file)

    # Non-loopback policy rejects runtime filesystem access with PermissionError.
    with pytest.raises(PermissionError):
        validate_motif_path(ok_file, allow_runtime_load=False, motifs_root=allowed)
    with pytest.raises(PermissionError):
        discover_motif_files(allowed, allow_runtime_load=False, motifs_root=allowed)

    # Outside motifs_root and symlink escaping motifs_root raise PermissionError.
    with pytest.raises(PermissionError):
        validate_motif_path(secret_file, allow_runtime_load=True, motifs_root=allowed)
    with pytest.raises(PermissionError):
        validate_motif_path(escape_link, allow_runtime_load=True, motifs_root=allowed)

    # Discovering the allowed directory skips the escaping symlink and keeps only ok.jaspar.
    found = discover_motif_files(allowed, allow_runtime_load=True, motifs_root=allowed)
    assert [f["name"] for f in found] == ["ok.jaspar"]

    engine = MishaEngine(moodspy_db, allow_runtime_motifs_load=False, motifs_root=allowed)
    try:
        with pytest.raises(PermissionError):
            engine.load_motif_collection_file(ok_file, check_policy=True)
        # Client-supplied text import does not touch the server filesystem, so it stays allowed.
        if moodspy_available()[0]:
            imp = engine.import_motif_collection_text(
                content=SAMPLE_JASPAR,
                name="uploaded_nonloop",
                filename="uploaded_nonloop.jaspar",
                fmt="auto",
            )
            assert imp["source"] == "upload"
            assert imp["n_motifs"] == 2
    finally:
        engine.shutdown()


def test_db_motifs_dir_autoload_reload_switch_and_security(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    """<GROOT>/motifs/ auto-loads lazily on startup, reload_db, and switch_db."""
    _require_moodspy()
    import shutil as _shutil

    allowed_root = tmp_path / "lab_root"
    outside_dir = tmp_path / "outside"
    allowed_root.mkdir()
    outside_dir.mkdir()

    def _make_mini_db(db_dir: Path, genome: str) -> Path:
        (db_dir / "tracks").mkdir(parents=True, exist_ok=True)
        (db_dir / "seq").mkdir(parents=True, exist_ok=True)
        (db_dir / "chrom_sizes.txt").write_text("chr1\t2000\n", encoding="utf-8")
        (db_dir / "seq" / "chr1.seq").write_bytes(b"ACGT" * 500)
        (db_dir / "genome_info.yaml").write_text(f"name: {genome}\n", encoding="utf-8")
        return db_dir

    db_mm10 = _make_mini_db(allowed_root / "mm10", "mm10")
    db_hg38 = _make_mini_db(allowed_root / "hg38", "hg38")

    shared_h14 = allowed_root / "H14CORE_meme_format.meme"
    shared_h14.write_text(SAMPLE_MEME, encoding="utf-8")
    shared_jaspar = allowed_root / "jaspar2024.jaspar"
    shared_jaspar.write_text(SAMPLE_JASPAR, encoding="utf-8")
    outside_secret = outside_dir / "secret.meme"
    outside_secret.write_text(SAMPLE_MEME, encoding="utf-8")

    # mm10/motifs has a symlink with clean alias name, a real file, a hidden file, a corrupt file, and a non-motif file
    mm10_motifs = db_mm10 / "motifs"
    mm10_motifs.mkdir()
    (mm10_motifs / "H14CORE.meme").symlink_to(shared_h14)
    (mm10_motifs / "JASPAR2024.jaspar").symlink_to(shared_jaspar)
    (mm10_motifs / ".hidden.meme").write_text(SAMPLE_MEME, encoding="utf-8")
    (mm10_motifs / "README.md").write_text("not motifs\n", encoding="utf-8")
    (mm10_motifs / "corrupt.meme").write_text("not a valid meme file at all\n", encoding="utf-8")

    # hg38/motifs has a HOMER file + an escaping symlink outside db_root/motifs_root
    hg38_motifs = db_hg38 / "motifs"
    hg38_motifs.mkdir()
    (hg38_motifs / "hg_klf.motif").write_text(SAMPLE_HOMER, encoding="utf-8")
    (hg38_motifs / "escape.meme").symlink_to(outside_secret)

    # 1. Startup auto-loads <GROOT>/motifs/, deduplicating any path already passed via CLI --motifs
    engine = MishaEngine(
        db_mm10,
        allow_runtime_db_switch=True,
        db_root=allowed_root,
        allow_runtime_motifs_load=True,
        motifs_root=allowed_root,
        initial_motif_collections=[("cli_jaspar", str(shared_jaspar))],
    )
    try:
        cols = engine.list_motif_collections()
        by_id = {c["id"]: c for c in cols}
        # CLI --motifs kept its explicit alias & source="file"; JASPAR2024 symlink was NOT duplicated
        assert set(by_id) == {"cli_jaspar", "H14CORE"}
        assert by_id["cli_jaspar"]["source"] == "file"
        assert by_id["H14CORE"]["source"] == "db"
        assert by_id["H14CORE"]["path"] == str(shared_h14.resolve())
        assert by_id["H14CORE"]["n_motifs"] == 1

        # Add an uploaded collection (must survive reload_db and switch_db)
        up = engine.import_motif_collection_text(
            content=SAMPLE_HOMER,
            name="user_upload",
            filename="user_upload.motif",
            fmt="homer",
        )
        assert up["source"] == "upload"

        # 2. reload_db picks up newly added/removed files in <GROOT>/motifs/
        (mm10_motifs / "extra_homer.motif").write_text(SAMPLE_HOMER, encoding="utf-8")
        meta_reloaded = engine.reload_db()
        reloaded_ids = {c["id"]: c["source"] for c in meta_reloaded["motif_collections"]}
        assert reloaded_ids == {
            "cli_jaspar": "file",
            "user_upload": "upload",
            "H14CORE": "db",
            "extra_homer": "db",
        }

        # 3. switch_db replaces mm10's DB collections with hg38's DB collections,
        #    preserves CLI "file" + "upload", and blocks symlink escaping db_root/motifs_root
        meta_hg38 = engine.switch_db(db_hg38)
        hg38_cols = {c["id"]: c["source"] for c in meta_hg38["motif_collections"]}
        assert hg38_cols == {
            "cli_jaspar": "file",
            "user_upload": "upload",
            "hg_klf": "db",
        }
        assert "H14CORE" not in hg38_cols
        assert "escape" not in hg38_cols

        # 4. Removing <GROOT>/motifs/ and reloading clears DB collections cleanly
        _shutil.rmtree(hg38_motifs)
        meta_empty = engine.reload_db()
        assert {c["id"]: c["source"] for c in meta_empty["motif_collections"]} == {
            "cli_jaspar": "file",
            "user_upload": "upload",
        }
    finally:
        engine.shutdown()

    # 5. Graceful no-op when moodspy is unavailable
    monkeypatch.setattr(moodspy_scan, "moodspy_available", lambda _d=None: (False, None))
    assert moodspy_scan.load_db_motif_collections(db_mm10) == []


# ---------------------------------------------------------------------------
# 2. REST API (/api/moodspy/*) via FastAPI TestClient
# ---------------------------------------------------------------------------


def test_api_moodspy_full_lifecycle(moodspy_db: Path) -> None:
    _require_moodspy()
    with TestClient(create_app(moodspy_db)) as client:
        meta = client.get("/api/meta")
        assert meta.status_code == 200
        meta_json = meta.json()
        assert "moodspy" in meta_json
        assert "motif_collections" in meta_json
        assert meta_json["moodspy"]["available"] is True
        assert meta_json["motif_collections"] == []

        info = client.get("/api/moodspy")
        assert info.status_code == 200
        assert info.json()["moodspy"]["max_span"] == MAX_MOODSPY_SPAN
        assert info.json()["collections"] == []

        # Import collection text
        r_imp = client.post(
            "/api/moodspy/collections/import",
            json={
                "content": SAMPLE_JASPAR,
                "name": "api_pair",
                "filename": "api_pair.jaspar",
                "fmt": "auto",
            },
        )
        assert r_imp.status_code == 200
        cid = r_imp.json()["loaded"]["id"]
        assert cid == "api_pair"
        assert len(r_imp.json()["collections"]) == 1

        # List motifs with query filter
        r_mot = client.get(f"/api/moodspy/collections/{cid}/motifs", params={"q": "ctcf"})
        assert r_mot.status_code == 200
        assert r_mot.json()["total"] == 1
        assert r_mot.json()["motifs"][0]["label"] == "MA0139.1_CTCF"

        # Scan region
        r_scan = client.post(
            "/api/moodspy/scan",
            json={
                "chrom": "chr1",
                "start": 0,
                "end": CHR1_LEN,
                "collection_id": cid,
                "p_cutoff": 1e-4,
                "bg": "even",
                "remove_overlaps": "opposite",
                "strand_mode": "both",
            },
        )
        assert r_scan.status_code == 200
        scan_data = r_scan.json()
        assert {h["motif"] for h in scan_data["hits"]} == {"MA0139.1_CTCF", "MA0099.2_AP1"}

        # Promote motif to browser PSSM
        r_prom = client.post(
            "/api/moodspy/collections/promote",
            json={"collection_id": cid, "label": "MA0139.1_CTCF"},
        )
        assert r_prom.status_code == 200
        assert r_prom.json()["pssm"]["id"] == "MA0139_1_CTCF"
        assert any(p["id"] == "MA0139_1_CTCF" for p in r_prom.json()["pssms"])

        # Delete collection
        r_del = client.delete(f"/api/moodspy/collections/{cid}")
        assert r_del.status_code == 200
        assert r_del.json()["deleted"] == cid
        assert r_del.json()["collections"] == []


def test_api_moodspy_error_status_codes(moodspy_db: Path, tmp_path: Path, monkeypatch) -> None:
    allowed = tmp_path / "allowed"
    outside = tmp_path / "outside"
    allowed.mkdir()
    outside.mkdir()
    ok_file = allowed / "ok.jaspar"
    ok_file.write_text(SAMPLE_JASPAR, encoding="utf-8")
    outside_file = outside / "out.jaspar"
    outside_file.write_text(SAMPLE_JASPAR, encoding="utf-8")
    escape_link = allowed / "escape.jaspar"
    escape_link.symlink_to(outside_file)

    # 403 when runtime motif loading is disabled (non-loopback policy)
    app_locked = create_app(moodspy_db, allow_runtime_motifs_load=False, motifs_root=allowed)
    with TestClient(app_locked) as client:
        meta = client.get("/api/meta")
        assert meta.status_code == 200
        assert meta.json()["moodspy"]["allow_runtime_load"] is False
        assert client.get("/api/moodspy").status_code == 200
        assert client.post("/api/moodspy/collections/discover", json={"path": str(allowed)}).status_code == 403
        assert client.post("/api/moodspy/collections/load", json={"path": str(ok_file)}).status_code == 403

    # 403 on outside path / escaping symlink; 404 on missing collection/motif; 400 on empty selection;
    # 422 on out-of-range HTTP p_cutoff; 409 on stale view token.
    app_open = create_app(moodspy_db, allow_runtime_motifs_load=True, motifs_root=allowed)
    with TestClient(app_open) as client:
        assert client.post("/api/moodspy/collections/load", json={"path": str(outside_file)}).status_code == 403
        assert client.post("/api/moodspy/collections/discover", json={"path": str(escape_link)}).status_code == 403
        assert client.post("/api/moodspy/collections/load", json={"path": str(escape_link)}).status_code == 403

        # 404 on unknown collection / motif
        assert client.get("/api/moodspy/collections/missing/motifs").status_code == 404
        assert client.delete("/api/moodspy/collections/missing").status_code == 404
        assert (
            client.post(
                "/api/moodspy/collections/promote",
                json={"collection_id": "missing", "label": "X"},
            ).status_code
            == 404
        )
        assert (
            client.post(
                "/api/moodspy/scan",
                json={"chrom": "chr1", "start": 0, "end": 100, "collection_id": "missing"},
            ).status_code
            == 404
        )

        # 400 on empty motif selection
        assert (
            client.post(
                "/api/moodspy/scan",
                json={"chrom": "chr1", "start": 0, "end": 100, "pssm_ids": []},
            ).status_code
            == 400
        )

        # Invalid p_cutoff is rejected by FastAPI request validation (422) and engine ValueError
        assert (
            client.post(
                "/api/moodspy/scan",
                json={"chrom": "chr1", "start": 0, "end": 100, "pssm_ids": ["CTCF"], "p_cutoff": 0.5},
            ).status_code
            == 422
        )
        with pytest.raises(ValueError, match="p_cutoff"):
            scan_sequence_with_moodspy(
                seq_str="ACGT" * 25,
                chrom="chr1",
                start=0,
                end=100,
                motif_items=[{"motif": object(), "label": "CTCF", "display_name": "CTCF", "pssm_id": "CTCF", "sig": "s"}],
                p_cutoff=0.5,
                scanner_cache=OrderedDict(),
                scanner_cache_lock=client.app.state.engine._moodspy_scanner_lock,
            )

        # 409 on stale X-View-Client / X-View-Seq
        r_fresh = client.get(
            "/api/genes",
            params={"chrom": "chr1", "start": 0, "end": 100},
            headers={"X-View-Client": "mspy-client", "X-View-Seq": "5"},
        )
        assert r_fresh.status_code == 200
        r_stale = client.post(
            "/api/moodspy/scan",
            json={"chrom": "chr1", "start": 0, "end": 100, "pssm_ids": ["CTCF"]},
            headers={"X-View-Client": "mspy-client", "X-View-Seq": "4"},
        )
        assert r_stale.status_code == 409

        # 400 when moodspy cannot be imported (ImportError)
        def _missing_moodspy(_dir: str | None = None) -> Any:
            raise ImportError("moodspy is not installed")

        monkeypatch.setattr(engine_moodspy, "import_moodspy", _missing_moodspy)
        monkeypatch.setattr(moodspy_scan, "import_moodspy", _missing_moodspy)

        r_no_mp_scan = client.post(
            "/api/moodspy/scan",
            json={"chrom": "chr1", "start": 0, "end": 100, "pssm_ids": ["CTCF"]},
        )
        assert r_no_mp_scan.status_code == 400
        assert "moodspy is not installed" in r_no_mp_scan.json()["detail"]

        r_no_mp_imp = client.post(
            "/api/moodspy/collections/import",
            json={"content": SAMPLE_JASPAR, "name": "nomp"},
        )
        assert r_no_mp_imp.status_code == 400
        assert "moodspy is not installed" in r_no_mp_imp.json()["detail"]

        r_no_mp_load = client.post(
            "/api/moodspy/collections/load",
            json={"path": str(ok_file)},
        )
        assert r_no_mp_load.status_code == 400
        assert "moodspy is not installed" in r_no_mp_load.json()["detail"]


# ---------------------------------------------------------------------------
# 3. CLI flags (cli.py)
# ---------------------------------------------------------------------------


def test_cli_moodspy_flags_and_nonloopback_policy(moodspy_db: Path, tmp_path: Path, run_cli) -> None:
    mroot = tmp_path / "motifs_root"
    mdir = tmp_path / "moodspy_checkout"
    models_root = tmp_path / "models_root"

    # Loopback with repeatable --motifs, --motifs-root, and --moodspy-dir
    seen, _, err = run_cli(
        "--db", str(moodspy_db),
        "--no-open",
        "--motifs", "/a.jaspar",
        "--motifs", "custom=/b.meme",
        "--motifs-root", str(mroot),
        "--moodspy-dir", str(mdir),
    )
    assert seen["initial_motif_collections"] == [(None, "/a.jaspar"), ("custom", "/b.meme")]
    assert seen["motifs_root"] == str(mroot)
    assert seen["moodspy_dir"] == str(mdir)
    assert seen["allow_runtime_motifs_load"] is True
    assert "without --motifs-root" not in err

    # Non-loopback default disables runtime motif file loading
    seen_nl, _, err_nl = run_cli("--db", str(moodspy_db), "--no-open", "--host", "0.0.0.0")
    assert seen_nl["allow_runtime_motifs_load"] is False
    assert seen_nl["motifs_root"] is None
    assert "without --motifs-root" not in err_nl

    # Non-loopback with --motifs-root enables loading confined to DIR without unconfined warning
    seen_mr, _, err_mr = run_cli(
        "--db", str(moodspy_db), "--no-open", "--host", "0.0.0.0", "--motifs-root", str(mroot)
    )
    assert seen_mr["allow_runtime_motifs_load"] is True
    assert seen_mr["motifs_root"] == str(mroot)
    assert "without --motifs-root" not in err_mr

    # Non-loopback with --models-root inherits motifs_root without unconfined warning
    seen_mod, _, err_mod = run_cli(
        "--db", str(moodspy_db), "--no-open", "--host", "0.0.0.0", "--models-root", str(models_root)
    )
    assert seen_mod["allow_runtime_motifs_load"] is True
    assert seen_mod["motifs_root"] == str(models_root)
    assert "without --motifs-root" not in err_mod

    # Non-loopback with --allow-model-load and no root warns on stderr
    seen_open, _, err_open = run_cli(
        "--db", str(moodspy_db), "--no-open", "--host", "0.0.0.0", "--allow-model-load"
    )
    assert seen_open["allow_runtime_motifs_load"] is True
    assert seen_open["motifs_root"] is None
    assert "--allow-model-load without --motifs-root (or --models-root)" in err_open


# ---------------------------------------------------------------------------
# 4. Frontend Node tests (moodspy.js, renderer.js, codegen.js, sessions.js)
# ---------------------------------------------------------------------------


def test_frontend_moodspy_exports_and_snippets() -> None:
    out = _run_node(
        r"""
const path = require("path");
const assert = require("assert");
const M = require(path.join(process.argv[1], "moodspy.js"));

// assignMotifColors: skips empties & duplicates, cycles palette
const cmap = M.assignMotifColors(["A", { label: "B" }, "A", "", { name: "C" }, null]);
assert.deepEqual(Object.keys(cmap), ["A", "B", "C"]);
assert.equal(cmap.A, M.MOTIF_HIT_PALETTE[0]);
assert.equal(cmap.B, M.MOTIF_HIT_PALETTE[1]);
assert.equal(cmap.C, M.MOTIF_HIT_PALETTE[2]);
const many = Array.from({ length: M.MOTIF_HIT_PALETTE.length + 1 }, (_, i) => `M${i}`);
const cmapMany = M.assignMotifColors(many);
assert.equal(cmapMany[`M${M.MOTIF_HIT_PALETTE.length}`], M.MOTIF_HIT_PALETTE[0]);

const scanRes = {
  chrom: "chr1",
  start: 1000,
  end: 2000,
  p_cutoff: 1e-4,
  bg_mode: "even",
  remove_overlaps: "opposite",
  strand_mode: "both",
  hits: [
    {
      chrom: "chr1",
      start: 1100,
      end: 1119,
      motif: "CTCF",
      motif_name: "CTCF\tMA0139",
      strand: "+",
      score: 18.5,
      pvalue: 1.2e-7,
      threshold: 11.2,
      seq: "GCCCCGCGGGAGGCAGGCC",
      match_seq: "GCCCCGCGGGAGGCAGGCC",
    },
    {
      chrom: "chr1",
      start: 1500,
      end: 1507,
      motif: "AP 1",
      motif_name: "AP-1",
      strand: "-",
      score: 12.1,
      pvalue: 6.1e-5,
      threshold: 11.0,
      seq: "TGACTCA",
      match_seq: "TGACTCA",
    },
  ],
};

// TSV export sanitizes embedded tabs/newlines and honors filterMotif
const tsvAll = M.buildMoodspyTsv(scanRes);
const tsvLines = tsvAll.trimEnd().split("\n");
assert.equal(tsvLines.length, 3);
assert.equal(tsvLines[0], "chrom\tstart\tend\tmotif\tmotif_name\tstrand\tscore\tpvalue\tthreshold\tseq\tmatch_seq");
assert.ok(tsvLines[1].includes("CTCF MA0139"));
assert.equal(tsvLines[1].split("\t").length, 11);
const tsvAp1 = M.buildMoodspyTsv(scanRes, "AP 1").trimEnd().split("\n");
assert.equal(tsvAp1.length, 2);
assert.ok(tsvAp1[1].startsWith("chr1\t1500\t1507\tAP 1\t"));

// BED6 export replaces whitespace in motif name and returns "" when filtered empty
const bedAll = M.buildMoodspyBed(scanRes).trimEnd().split("\n");
assert.deepEqual(bedAll, [
  "chr1\t1100\t1119\tCTCF\t18.5\t+",
  "chr1\t1500\t1507\tAP_1\t12.1\t-",
]);
assert.equal(M.buildMoodspyBed(scanRes, "NO_SUCH"), "");

// Python snippet: browser PSSMs mode with custom background and datasets
const pyPssm = M.buildMoodspyPythonSnippet(scanRes, {
  dbPath: "/db/mm10",
  datasets: ["/ds/extra"],
  bg: [0.3, 0.2, 0.2, 0.3],
  params: { p_cutoff: 1e-4, bg: [0.3, 0.2, 0.2, 0.3], remove_overlaps: "opposite", strand_mode: "fwd" },
  pssms: [
    { id: "AP1", name: "AP-1 (TGACTCA)", matrix: [[0.01, 0.01, 0.01, 0.97], [0.97, 0.01, 0.01, 0.01], [0.01, 0.97, 0.01, 0.01]] },
  ],
});

// Python snippet: external collection path + subset filter + remove_overlaps="any"
const pyCollSub = M.buildMoodspyPythonSnippet(scanRes, {
  dbPath: "/db/mm10",
  collectionPath: "/data/jaspar.jaspar",
  motifLabels: ["MA0139.1_CTCF", "MA0099.2_AP1"],
  totalCollectionMotifs: 10,
  params: { p_cutoff: 5e-5, bg: "subject", remove_overlaps: "any", strand_mode: "rev" },
});

// Python snippet: full collection (no subset filter), remove_overlaps="none", newline chrom safety
const pyCollFull = M.buildMoodspyPythonSnippet(
  { chrom: "chr1\n# evil", start: 10, end: 200 },
  {
    dbPath: "/db/mm10",
    collectionPath: "/data/all.meme",
    motifLabels: ["M1", "M2"],
    totalCollectionMotifs: 2,
    params: { p_cutoff: 1e-4, bg: "even", remove_overlaps: "none", strand_mode: "both" },
  }
);

process.stdout.write(JSON.stringify({ pyPssm, pyCollSub, pyCollFull }));
""",
        str(STATIC_DIR),
    )
    data = json.loads(out)

    py_pssm = data["pyPssm"]
    compile(py_pssm, "<moodspy_pssm_snippet>", "exec")
    assert "import numpy as np" in py_pssm
    assert 'pm.gdataset_load("/ds/extra")' in py_pssm
    assert "mpy.Motif.from_probabilities(" in py_pssm
    assert "bg=np.array([0.3, 0.2, 0.2, 0.3], dtype=float)" in py_pssm
    assert 'hits = hits[hits["strand"] == "+"].reset_index(drop=True)' in py_pssm
    assert 'mpy.remove_overlaps(hits, strands="opposite")' in py_pssm

    py_coll_sub = data["pyCollSub"]
    compile(py_coll_sub, "<moodspy_coll_sub_snippet>", "exec")
    assert 'motifs = mpy.read_motifs("/data/jaspar.jaspar")' in py_coll_sub
    assert 'selected = {"MA0139.1_CTCF", "MA0099.2_AP1"}' in py_coll_sub
    assert 'bg="subject"' in py_coll_sub
    assert 'hits = hits[hits["strand"] == "-"].reset_index(drop=True)' in py_coll_sub
    assert 'mpy.remove_overlaps(hits, strands="any")' in py_coll_sub

    py_coll_full = data["pyCollFull"]
    compile(py_coll_full, "<moodspy_coll_full_snippet>", "exec")
    assert "selected =" not in py_coll_full
    assert "remove_overlaps" not in py_coll_full
    assert py_coll_full.splitlines()[0] == "# Reproducible moodspy scan for chr1 # evil:10-200"


def test_frontend_renderer_draw_moodspy_hits_track() -> None:
    _run_node(
        r"""
const fs = require("fs");
const path = require("path");
const vm = require("vm");
const assert = require("assert");

const rendererSrc = fs.readFileSync(process.argv[1], "utf8");
const M = require(path.join(path.dirname(process.argv[1]), "moodspy.js"));

const sandbox = {
  window: { devicePixelRatio: 1 },
  Math, Number, String, Array, Object, Set, Map, Float64Array, Int32Array, Uint8Array, Uint8ClampedArray,
  parseInt, parseFloat, isNaN, isFinite,
};
vm.createContext(sandbox);
vm.runInContext(rendererSrc, sandbox);
const R = sandbox.window.MishaRenderer;

assert.ok(Array.isArray(R.MOODSPY_MOTIF_PALETTE));
assert.equal(R.MOODSPY_MOTIF_PALETTE.length, 12);
assert.deepEqual([...R.MOODSPY_MOTIF_PALETTE], [...M.MOTIF_HIT_PALETTE]);

function makeCanvas(w = 800, h = 76) {
  const texts = [];
  const ctx = {
    fillStyle: "", strokeStyle: "", font: "", textAlign: "left", textBaseline: "top",
    lineWidth: 1, globalAlpha: 1,
    setTransform() {}, save() {}, restore() {},
    fillRect() {}, strokeRect() {}, rect() {}, clip() {},
    beginPath() {}, closePath() {}, moveTo() {}, lineTo() {}, arc() {}, fill() {}, stroke() {},
    setLineDash() {},
    fillText(text, x, y) { texts.push({ text: String(text), x, y }); },
    measureText(text) { return { width: String(text).length * 6 }; },
  };
  return {
    width: 0, height: 0, texts,
    getBoundingClientRect: () => ({ width: w, height: h }),
    getContext: () => ctx,
  };
}

const hitCtcf = { chrom: "chr1", start: 100, end: 180, motif: "CTCF", motif_name: "CTCF", strand: "+", score: 17.5 };
const hitAp1 = { chrom: "chr1", start: 300, end: 307, motif: "AP1", motif_name: "AP-1", strand: "-", score: 12.1 };
const hitOut = { chrom: "chr1", start: 900, end: 920, motif: "OUT", motif_name: "OUT", strand: "+", score: 9.0 };
const hitOtherChrom = { chrom: "chr2", start: 120, end: 140, motif: "CHR2", motif_name: "CHR2", strand: "+", score: 10.0 };

const track = {
  region: { chrom: "chr1", start: 50, end: 500 },
  hits: [hitCtcf, hitAp1, hitOut, hitOtherChrom],
  showLabels: true,
};

// Normal render returns exact hit payloads for visible in-chrom hits only
const c1 = makeCanvas();
const boxes = R.drawMoodspyHitsTrack(c1, 0, 500, track, "dark", null, null, { chrom: "chr1" });
assert.equal(boxes.length, 2);
assert.deepEqual(boxes[0].hit, hitCtcf);
assert.deepEqual(boxes[1].hit, hitAp1);
assert.ok(boxes[0].x1 - boxes[0].x0 >= 5 && boxes[0].y1 > boxes[0].y0);
assert.ok(c1.texts.some((t) => t.text === "CTCF"));

// showLabels: false suppresses on-pill labels (fewer fillText calls than showLabels: true)
const cNoLbl = makeCanvas();
const boxesNoLbl = R.drawMoodspyHitsTrack(
  cNoLbl, 0, 500, { ...track, showLabels: false }, "dark", null, null, { chrom: "chr1" }
);
assert.equal(boxesNoLbl.length, 2);
assert.ok(cNoLbl.texts.length < c1.texts.length);

// filterMotif narrows rendered hits
const cFilt = makeCanvas();
const filtBoxes = R.drawMoodspyHitsTrack(
  cFilt, 0, 500, { ...track, filterMotif: "AP1" }, "light", null, null, { chrom: "chr1" }
);
assert.equal(filtBoxes.length, 1);
assert.deepEqual(filtBoxes[0].hit, hitAp1);

// filterMotif with zero matches shows empty message
const cFiltEmpty = makeCanvas();
assert.deepEqual(
  R.drawMoodspyHitsTrack(cFiltEmpty, 0, 500, { ...track, filterMotif: "MISSING" }, "dark", null, null, { chrom: "chr1" }),
  []
);
assert.ok(cFiltEmpty.texts.some((t) => t.text === "No MISSING hits in view"));

// Empty hits view
const cEmpty = makeCanvas();
assert.deepEqual(R.drawMoodspyHitsTrack(cEmpty, 0, 500, { hits: [] }, "dark", null, null, { chrom: "chr1" }), []);
assert.ok(cEmpty.texts.some((t) => t.text === "No moodspy hits in view"));

// Other chromosome region view
const cOther = makeCanvas();
assert.deepEqual(
  R.drawMoodspyHitsTrack(
    cOther, 0, 500, { region: { chrom: "chr2", start: 0, end: 500 }, hits: [] }, "dark", null, null, { chrom: "chr1" }
  ),
  []
);
assert.ok(cOther.texts.some((t) => t.text === "Scanned region is on chr2"));

// Error and null track safety
const cErr = makeCanvas();
assert.deepEqual(R.drawMoodspyHitsTrack(cErr, 0, 500, { error: "boom" }, "dark", null, null, { chrom: "chr1" }), []);
assert.ok(cErr.texts.some((t) => t.text === "Error: boom"));
assert.deepEqual(R.drawMoodspyHitsTrack(makeCanvas(), 0, 500, null, "dark", null, null, { chrom: "chr1" }), []);
""",
        str(RENDERER_JS),
    )


def test_frontend_codegen_pygt_moodspy_hits() -> None:
    out = _run_node(
        r"""
const fs = require("fs");
const path = require("path");
const vm = require("vm");

const staticDir = process.argv[1];
const rendererSrc = fs.readFileSync(path.join(staticDir, "renderer.js"), "utf8");
const sandbox = {
  window: { devicePixelRatio: 1 },
  Math, Number, String, Array, Object, Set, Map, Float64Array, Int32Array, Uint8Array, Uint8ClampedArray,
  parseInt, parseFloat, isNaN, isFinite,
};
vm.createContext(sandbox);
vm.runInContext(rendererSrc, sandbox);
const R = sandbox.window.MishaRenderer;
const MishaUtils = require(path.join(staticDir, "utils.js"));
const MishaGroups = require(path.join(staticDir, "groups.js"));
const MishaCodegen = require(path.join(staticDir, "codegen.js"));

const CTCF_PSSM = {
  id: "CTCF",
  name: "CTCF (MA0139)",
  prior: 0.01,
  length: 3,
  matrix: [[0.1, 0.7, 0.1, 0.1], [0.25, 0.25, 0.25, 0.25], [0.05, 0.05, 0.85, 0.05]],
};
const AP1_PSSM = {
  id: "AP1",
  name: "AP-1 (FOS/JUN)",
  prior: 0.01,
  length: 2,
  matrix: [[0.05, 0.05, 0.05, 0.85], [0.05, 0.05, 0.85, 0.05]],
};

function makeState(tracks, extra = {}) {
  const baseMeta = {
    genome: "mm10",
    db_path: "/db/mm10",
    datasets: [],
    vtracks: [],
    seq_edits: [],
    model_vtracks: [],
    motif_collections: [
      { id: "jaspar2024", name: "JASPAR 2024", source: "file", path: "/ref/jaspar2024.meme", n_motifs: 800 },
      { id: "uploaded_col", name: "Uploaded", source: "upload", path: null, n_motifs: 2 },
    ],
  };
  return Object.assign({
    chrom: "chr1", start: 1000, end: 4000, theme: "dark", showEditBands: false,
    meta: Object.assign(baseMeta, extra.meta || {}),
    tracks, trackGroups: {}, pssmMap: { CTCF: CTCF_PSSM, AP1: AP1_PSSM }, modelMap: {}, fragMap: {},
    data: { signals: {}, pssmHits: {}, intervals: {}, hic: {}, fragments: {} },
  }, extra.state || {});
}

function build(tracks, extra = {}) {
  const state = makeState(tracks, extra);
  return MishaCodegen.buildPygtSnippet({
    state,
    R,
    sanitizeIdent: MishaUtils.sanitizeIdent,
    pyCommentText: MishaUtils.pyCommentText,
    isTrackInCollapsedGroup: (t) => MishaGroups.isTrackInCollapsedGroup(state, t),
  });
}

const baseHits = [
  { chrom: "chr1", start: 1200, end: 1219, motif: "CTCF", strand: "+", score: 17.5, color: "#38bdf8" },
  { chrom: "chr1", start: 2000, end: 2007, motif: "AP1", strand: "-", score: 12.2 },
  { chrom: "chr1", start: 5000, end: 5010, motif: "OUT", strand: "+", score: 9.0 },
  { chrom: "chr2", start: 1500, end: 1510, motif: "CHR2", strand: "+", score: 11.0 },
];

// 1. Live recomputation from a file-backed collection (2 tracks share one read_motifs call:
//    track 1 = full collection on sub-region; track 2 = subset + filterMotif on full view)
const codeFileCol = build([
  {
    id: "c1", kind: "moodspy_hits", label: "JASPAR Sub", height: 76,
    region: { chrom: "chr1", start: 1500, end: 2500 },
    scanParams: {
      collection_id: "jaspar2024", motif_labels: null, p_cutoff: 1e-4, bg: "subject",
      remove_overlaps: "opposite", strand_mode: "both", max_hits: 2000,
    },
    hits: baseHits.slice(0, 2),
  },
  {
    id: "c2", kind: "moodspy_hits", label: "JASPAR Subset", height: 76,
    region: { chrom: "chr1", start: 1000, end: 4000 },
    filterMotif: "MA0139.1_CTCF",
    scanParams: {
      collection_id: "jaspar2024", motif_labels: ["MA0139.1_CTCF", "MA0099.2_AP1"], p_cutoff: 5e-5, bg: "even",
      remove_overlaps: "any", strand_mode: "fwd", max_hits: 500,
    },
    hits: [{ chrom: "chr1", start: 1200, end: 1219, motif: "MA0139.1_CTCF", strand: "+", score: 17.5, color: "#38bdf8" }],
  },
]);

// 2. Live recomputation from browser PSSMs
const codeBrowserPssms = build([
  {
    id: "b1", kind: "moodspy_hits", label: "Browser Scan", height: 76,
    region: { chrom: "chr1", start: 1000, end: 4000 },
    scanParams: {
      collection_id: null, pssm_ids: ["CTCF", "AP1"], p_cutoff: 5e-5, bg: "even",
      remove_overlaps: "opposite", strand_mode: "both", max_hits: 2000,
    },
    hits: baseHits.slice(0, 2),
  },
]);

// 3. Uploaded collection (no path on disk) falls back gracefully to embedded hits + comment
const codeUploadFallback = build([
  {
    id: "u1", kind: "moodspy_hits", label: "Uploaded Scan", height: 76,
    region: { chrom: "chr1", start: 1000, end: 4000 },
    scanParams: { collection_id: "uploaded_col", p_cutoff: 5e-5, bg: "even" },
    hits: baseHits,
  },
]);

// 4. Non-overlapping scanned region is skipped cleanly without importing moodspy
const codeDisjointReg = build([
  {
    id: "d1", kind: "moodspy_hits", label: "Far Scan", height: 76,
    region: { chrom: "chr1", start: 9000, end: 12000 },
    scanParams: { collection_id: "jaspar2024", p_cutoff: 5e-5, bg: "even" },
    hits: [],
  },
]);

// 5. Fallback behavior when scanParams is absent (embedded hits, filterMotif, showLabels=false, empty)
const codeAll = build([{ id: "m1", kind: "moodspy_hits", label: "Scan Hits", height: 76, hits: baseHits }]);
const codeFilt = build([{ id: "m2", kind: "moodspy_hits", label: "CTCF Only", filterMotif: "CTCF", hits: baseHits }]);
const codeNoLbl = build([{ id: "m3", kind: "moodspy_hits", label: "No Labels", showLabels: false, hits: baseHits }]);
const codeEmpty = build([{ id: "m4", kind: "moodspy_hits", label: "Empty Scan", hits: [baseHits[2], baseHits[3]] }]);

process.stdout.write(JSON.stringify({
  codeFileCol, codeBrowserPssms, codeUploadFallback, codeDisjointReg,
  codeAll, codeFilt, codeNoLbl, codeEmpty,
}));
""",
        str(STATIC_DIR),
    )
    data = json.loads(out)

    code_col = data["codeFileCol"]
    compile(code_col, "<pygt_moodspy_filecol>", "exec")
    assert "import moodspy as mpy" in code_col
    assert "def moodspy_hits(" in code_col
    assert "# Multi-motif moodspy scan tracks" not in code_col
    assert code_col.count('mpy.read_motifs("/ref/jaspar2024.meme")') == 1
    assert 'pm.gintervals("chr1", 1500, 2500)' in code_col
    assert 'p_cutoff=0.0001, bg="subject", remove_overlaps="opposite", max_hits=2000' in code_col
    assert '{"MA0139.1_CTCF", "MA0099.2_AP1"}' in code_col
    assert 'p_cutoff=0.00005, bg="even", remove_overlaps="any", strand_mode="fwd", max_hits=500, filter_motif="MA0139.1_CTCF"' in code_col
    assert "pd.DataFrame([" not in code_col
    assert 'pygt.intervals(ms_jaspar_sub, axes[0], region, color_by="motif"' in code_col
    assert 'pygt.intervals(ms_jaspar_subset, axes[1], region, color_by="motif"' in code_col

    code_pssm = data["codeBrowserPssms"]
    compile(code_pssm, "<pygt_moodspy_pssms>", "exec")
    assert "import moodspy as mpy" in code_pssm
    assert "def moodspy_hits(" in code_pssm
    assert "pssm_ctcf = pd.DataFrame([" in code_pssm
    assert "pssm_ap1 = pd.DataFrame([" in code_pssm
    assert 'mpy.Motif.from_probabilities(pssm_ctcf[list("ACGT")].to_numpy(dtype=float).T, id="CTCF", name="CTCF", nsites=100)' in code_pssm
    assert 'mpy.Motif.from_probabilities(pssm_ap1[list("ACGT")].to_numpy(dtype=float).T, id="AP1", name="AP1", nsites=100)' in code_pssm
    assert 'moodspy_hits(motifs_browser_scan, vp, p_cutoff=0.00005, bg="even", remove_overlaps="opposite", max_hits=2000)' in code_pssm

    code_up = data["codeUploadFallback"]
    compile(code_up, "<pygt_moodspy_upload>", "exec")
    assert "import moodspy as mpy" not in code_up
    assert "def moodspy_hits(" not in code_up
    assert 'Uploaded motif collection "Uploaded" has no file path on disk' in code_up
    assert '["chr1", 1200, 1219, "CTCF", "+", 17.5]' in code_up

    code_disj = data["codeDisjointReg"]
    compile(code_disj, "<pygt_moodspy_disjoint>", "exec")
    assert "import moodspy as mpy" not in code_disj
    assert "def moodspy_hits(" not in code_disj
    assert "# Not drawn:" in code_disj
    assert "Far Scan: scanned region chr1:9000-12000 does not overlap chr1:1000-4000" in code_disj

    code_all = data["codeAll"]
    compile(code_all, "<pygt_moodspy_all>", "exec")
    assert 'columns=["chrom", "start", "end", "motif", "strand", "score"]' in code_all
    assert '["chr1", 1200, 1219, "CTCF", "+", 17.5]' in code_all
    assert '["chr1", 2000, 2007, "AP1", "-", 12.2]' in code_all
    assert '"OUT"' not in code_all
    assert '"CHR2"' not in code_all
    assert 'color_by="motif"' in code_all
    assert 'strand="strand"' in code_all
    assert 'label_by="motif"' in code_all
    assert 'label="Scan Hits"' in code_all

    code_filt = data["codeFilt"]
    compile(code_filt, "<pygt_moodspy_filt>", "exec")
    assert '"CTCF"' in code_filt
    assert '"AP1"' not in code_filt

    code_no_lbl = data["codeNoLbl"]
    compile(code_no_lbl, "<pygt_moodspy_nolbl>", "exec")
    assert 'label_by="motif"' not in code_no_lbl

    code_empty = data["codeEmpty"]
    compile(code_empty, "<pygt_moodspy_empty>", "exec")
    assert "pd.DataFrame([" not in code_empty
    assert "# Not drawn:" in code_empty
    assert "Empty Scan: no moodspy hits overlapping chr1:1000-4000" in code_empty


def test_frontend_codegen_pygt_moodspy_hits_executes_live(
    moodspy_db: Path, tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    """Execute the generated pygenomic_tracks script live and verify parity with engine scans."""
    _require_moodspy()
    import types

    jaspar_file = tmp_path / "pair.jaspar"
    jaspar_file.write_text(SAMPLE_JASPAR, encoding="utf-8")

    engine = MishaEngine(moodspy_db)
    try:
        engine.load_motif_collection_file(jaspar_file, alias="jpair")
        pssm_scan = engine.scan_region_moodspy(
            chrom="chr1",
            start=0,
            end=CHR1_LEN,
            pssm_ids=["CTCF", "AP1", "Ebox_CAGCTG"],
            p_cutoff=5e-4,
            bg="even",
            remove_overlaps="opposite",
            strand_mode="both",
        )
        col_scan = engine.scan_region_moodspy(
            chrom="chr1",
            start=0,
            end=CHR1_LEN,
            collection_id="jpair",
            motif_labels=["MA0139.1_CTCF", "MA0099.2_AP1"],
            p_cutoff=1e-4,
            bg="even",
            remove_overlaps="opposite",
            strand_mode="both",
        )
        meta = engine.get_metadata()
    finally:
        engine.shutdown()

    pssm_map = {p["id"]: p for p in meta["pssms"] if p["id"] in {"CTCF", "AP1", "Ebox_CAGCTG"}}
    payload = {
        "dbPath": str(moodspy_db),
        "chrom": "chr1",
        "start": 0,
        "end": CHR1_LEN,
        "pssmMap": pssm_map,
        "collections": meta["motif_collections"],
        "tracks": [
            {
                "id": "t_pssm",
                "kind": "moodspy_hits",
                "label": "Browser Motifs",
                "height": 76,
                "region": {"chrom": "chr1", "start": 0, "end": CHR1_LEN},
                "scanParams": {
                    "collection_id": None,
                    "pssm_ids": ["CTCF", "AP1", "Ebox_CAGCTG"],
                    "p_cutoff": 5e-4,
                    "bg": "even",
                    "remove_overlaps": "opposite",
                    "strand_mode": "both",
                    "max_hits": 2000,
                },
                "hits": pssm_scan["hits"],
            },
            {
                "id": "t_col",
                "kind": "moodspy_hits",
                "label": "JASPAR Pair",
                "height": 76,
                "region": {"chrom": "chr1", "start": 0, "end": CHR1_LEN},
                "scanParams": {
                    "collection_id": "jpair",
                    "collection_path": str(jaspar_file.resolve()),
                    "motif_labels": ["MA0139.1_CTCF", "MA0099.2_AP1"],
                    "p_cutoff": 1e-4,
                    "bg": "even",
                    "remove_overlaps": "opposite",
                    "strand_mode": "both",
                    "max_hits": 2000,
                },
                "hits": col_scan["hits"],
            },
        ],
    }

    code = _run_node(
        r"""
const fs = require("fs");
const path = require("path");
const vm = require("vm");
const staticDir = process.argv[1];
const payload = JSON.parse(process.argv[2]);
const rendererSrc = fs.readFileSync(path.join(staticDir, "renderer.js"), "utf8");
const sandbox = {
  window: { devicePixelRatio: 1 },
  Math, Number, String, Array, Object, Set, Map, Float64Array, Int32Array, Uint8Array, Uint8ClampedArray,
  parseInt, parseFloat, isNaN, isFinite,
};
vm.createContext(sandbox);
vm.runInContext(rendererSrc, sandbox);
const R = sandbox.window.MishaRenderer;
const MishaUtils = require(path.join(staticDir, "utils.js"));
const MishaGroups = require(path.join(staticDir, "groups.js"));
const MishaCodegen = require(path.join(staticDir, "codegen.js"));

const state = {
  chrom: payload.chrom, start: payload.start, end: payload.end, theme: "dark", showEditBands: false,
  meta: {
    genome: "mm10", db_path: payload.dbPath, datasets: [], vtracks: [], seq_edits: [],
    model_vtracks: [], motif_collections: payload.collections,
  },
  tracks: payload.tracks, trackGroups: {}, pssmMap: payload.pssmMap, modelMap: {}, fragMap: {},
  data: { signals: {}, pssmHits: {}, intervals: {}, hic: {}, fragments: {} },
};
const code = MishaCodegen.buildPygtSnippet({
  state,
  R,
  sanitizeIdent: MishaUtils.sanitizeIdent,
  pyCommentText: MishaUtils.pyCommentText,
  isTrackInCollapsedGroup: (t) => MishaGroups.isTrackInCollapsedGroup(state, t),
});
process.stdout.write(code);
""",
        str(STATIC_DIR),
        json.dumps(payload),
    )

    captured: list[tuple[str, Any, dict[str, Any]]] = []

    class _FakeFig:
        def savefig(self, *args: Any, **kwargs: Any) -> None:
            pass

    fake_pygt = types.ModuleType("pygenomic_tracks")
    fake_pygt.Region = lambda chrom, start, end: (chrom, start, end)
    fake_pygt.figure = lambda region, heights, width=10: (_FakeFig(), [f"ax{i}" for i in range(len(heights))])

    def _fake_intervals(df: Any, ax: Any, region: Any, **kwargs: Any) -> Any:
        captured.append((str(kwargs.get("label", "")), df.copy(), kwargs))
        return ax

    fake_pygt.intervals = _fake_intervals
    monkeypatch.setitem(sys.modules, "pygenomic_tracks", fake_pygt)

    ns: dict[str, Any] = {}
    exec(compile(code, "<pygt_moodspy_live_exec>", "exec"), ns)

    assert len(captured) == 2
    lbl0, df0, kw0 = captured[0]
    lbl1, df1, kw1 = captured[1]
    assert lbl0 == "Browser Motifs"
    assert lbl1 == "JASPAR Pair"
    assert kw0["color_by"] == "motif" and kw0["strand"] == "strand"
    assert kw1["color_by"] == "motif" and kw1["strand"] == "strand"

    got_pssm = {(r.chrom, int(r.start), int(r.end), str(r.motif), str(r.strand)) for r in df0.itertuples()}
    exp_pssm = {(h["chrom"], h["start"], h["end"], h["motif"], h["strand"]) for h in pssm_scan["hits"]}
    assert got_pssm == exp_pssm

    got_col = {(r.chrom, int(r.start), int(r.end), str(r.motif), str(r.strand)) for r in df1.itertuples()}
    exp_col = {(h["chrom"], h["start"], h["end"], h["motif"], h["strand"]) for h in col_scan["hits"]}
    assert got_col == exp_col


def test_frontend_sessions_compact_and_restore_moodspy_hits() -> None:
    _run_node(
        r"""
const path = require("path");
const assert = require("assert");

const staticDir = process.argv[1];
const MishaUtils = require(path.join(staticDir, "utils.js"));
const MishaSessions = require(path.join(staticDir, "sessions.js"));
const MishaGroups = require(path.join(staticDir, "groups.js"));

globalThis.window = {
  location: { href: "http://127.0.0.1/", hash: "", pathname: "/", search: "" },
};
globalThis.history = { replaceState() {} };
globalThis.localStorage = { getItem: () => null, setItem() {}, removeItem() {} };
globalThis.console = Object.assign({}, console, { warn: () => {} });

// 1. compactTrackForUrl drops heavy hits/motifs arrays and omits defaults
const compacted = MishaSessions.compactTrackForUrl(
  {
    kind: "moodspy_hits",
    label: "Scan 1",
    groupId: "g1",
    region: { chrom: "chr1", start: 100, end: 500, extra: "drop" },
    filterMotif: "CTCF",
    showLabels: false,
    height: 76,
    hits: [{ chrom: "chr1", start: 120, end: 139, motif: "CTCF", strand: "+", score: 15.0 }],
    motifs: [{ label: "CTCF", color: "#38bdf8" }],
    scanParams: { p_cutoff: 1e-4 },
  },
  { g1: { id: "g1", label: "Group" } }
);
assert.deepEqual(compacted, {
  kind: "moodspy_hits",
  groupId: "g1",
  label: "Scan 1",
  region: { chrom: "chr1", start: 100, end: 500 },
  filterMotif: "CTCF",
  showLabels: false,
});
assert.equal("hits" in compacted, false);
assert.equal("motifs" in compacted, false);
assert.equal("height" in compacted, false);

const compactedDefault = MishaSessions.compactTrackForUrl(
  { kind: "moodspy_hits", showLabels: true, height: 110, hits: [], motifs: [] },
  {}
);
assert.deepEqual(compactedDefault, { kind: "moodspy_hits", height: 110 });

// 2. applySession sanitizes and restores moodspy_hits with default height 76
const state = {
  chrom: "chr1", start: 0, end: 5000, chromSizes: { chr1: 5000 },
  meta: { genome: "g", db_path: "/db", vtracks: [], seq_edits: [], pssms: [], tracks: [], intervals: [] },
  trackMap: {}, track2dMap: {}, pssmMap: {}, modelMap: {},
  tracks: [], trackGroups: {}, hitBoxes: {},
  data: { signals: {}, fragments: {}, hic: {}, pssmHits: {}, intervals: {}, genes: null, sequence: null },
  modelPending: {}, model2dPending: {}, hicPending: {},
  fetchTimer: null, abortCtrl: null,
  modelFetchTimer: null, modelAbortCtrl: null, modelViewSeq: 0,
  model2dFetchTimer: null, model2dAbortCtrl: null, model2dViewSeq: 0,
  hicFetchTimer: null, hicAbortCtrl: null, hicViewSeq: 0,
  fetchedWidthPx: 0, resizeTimer: null, statusNotice: "",
  saveTimer: null, urlSyncTimer: null, urlHashTimer: null, urlSyncSeq: 0, dbSwitchGen: 0,
  urlStateToken: "", sessionReady: false, suppressAutoSaveUntilEdit: false,
  hicHoverAnchors: null, history: [], historyIdx: -1, theme: "dark",
  colorIdx: 0, nextId: 1,
};

let seqId = 0;
const ctx = {
  state,
  el: {},
  VIEW_CLIENT_ID: "test",
  MAX_HEATMAP_TRACKS: MishaUtils.MAX_HEATMAP_TRACKS,
  genId: (p) => `${p}_${++seqId}`,
  nextColor: () => "#38bdf8",
  safeNum: MishaUtils.safeNum,
  safeColor: MishaUtils.safeColor,
  safeDecodeURIComponent: MishaUtils.safeDecodeURIComponent,
  bytesToBase64Url: MishaUtils.bytesToBase64Url,
  base64UrlToBytes: MishaUtils.base64UrlToBytes,
  localStorage: globalThis.localStorage,
  isSessionEntry: MishaUtils.isSessionEntry,
  sessionEntries: MishaUtils.sessionEntries,
  applySignalDisplayDefaults: MishaUtils.applySignalDisplayDefaults,
  applyHicDisplayDefaults: MishaUtils.applyHicDisplayDefaults,
  toEditPayloadOp: MishaUtils.toEditPayloadOp,
  cancelViewportFetches: () => {},
  normalizeTrackGroupContiguity: () => MishaGroups.normalizeTrackGroupContiguity(state),
  closeTrackPopover: () => {},
  syncModelIndexes: () => {},
  collectActiveModelVtracks: () => [],
  renderSidebar: () => {},
  renderTrackList: () => {},
  syncTopbar: () => {},
  scheduleFetch: () => {},
  fetchCytobands: () => {},
  resolveChromName: (c) => (c === "chr1" ? "chr1" : null),
  clampRegion: (c, s, e) => ({ chrom: c, start: Math.max(0, s), end: Math.min(5000, e) }),
  setStatus: () => {},
  apiJson: async () => ({}),
  R: { formatCoord: String, formatBp: String },
  getCanvasWidth: () => 800,
  isTrackInCollapsedGroup: () => false,
  isModelSignalTrack: () => false,
  updateTrackBadges: () => {},
  redrawAll: () => {},
  clearTimeout, setTimeout, AbortController, encodeURIComponent,
};

const sessMod = MishaSessions.create(ctx);

(async () => {
  const ok = await sessMod.applySession({
    tracks: [
      {
        kind: "moodspy_hits",
        region: { chrom: "chr1", start: -10, end: 2000 },
        scanParams: {
          p_cutoff: 99,
          bg: [0.3, 0.2, 0.2, 0.3],
          remove_overlaps: "opposite",
          strand_mode: "both",
          max_hits: 99999,
          collection_id: "my_col",
          collection_path: "/ref/my_col.meme",
          pssm_ids: ["CTCF", 123],
          motif_labels: ["MA0139.1_CTCF", null],
        },
        motifs: [{ label: "CTCF", color: "not-a-color" }, null],
        hits: [
          {
            start: 100, end: 119, motif: "CTCF", motif_name: "CTCF (MA0139)",
            strand: "+", score: 17.5, pvalue: 1e-6, threshold: 11.0,
            seq: "GCCCCGCGGGAGGCAGGCC", match_seq: "GCCCCGCGGGAGGCAGGCC", pssm_id: "CTCF",
          },
          { start: 200, end: 190, motif: "BAD_INVERTED" },
          { start: 300, end: 307, motif: "AP1", strand: "-", score: "12.3" },
          null,
        ],
        filterMotif: "",
        showLabels: false,
      },
      {
        kind: "moodspy_hits",
        region: { chrom: "chr1", start: 500, end: 400 },
        hits: [],
      },
    ],
  });
  assert.equal(ok, true);
  assert.equal(state.tracks.length, 2);

  const t0 = state.tracks[0];
  assert.equal(t0.height, 76);
  assert.deepEqual(t0.region, { chrom: "chr1", start: 0, end: 2000 });
  assert.equal(t0.label, "Motif scan (chr1:0-2000)");
  assert.equal(t0.filterMotif, null);
  assert.equal(t0.showLabels, false);
  assert.equal(t0.scanParams.p_cutoff, 0.1);
  assert.equal(t0.scanParams.max_hits, 5000);
  assert.equal(t0.scanParams.collection_path, "/ref/my_col.meme");
  assert.deepEqual(t0.scanParams.pssm_ids, ["CTCF"]);
  assert.deepEqual(t0.scanParams.motif_labels, ["MA0139.1_CTCF"]);
  assert.equal(t0.motifs.length, 1);
  assert.equal(t0.hits.length, 2);
  assert.equal(t0.hits[0].chrom, "chr1");
  assert.equal(t0.hits[0].pssm_id, "CTCF");
  assert.equal(t0.hits[1].strand, "-");
  assert.equal(t0.hits[1].score, 12.3);

  const t1 = state.tracks[1];
  assert.equal(t1.height, 76);
  assert.equal(t1.region, null);
  assert.equal(t1.label, "Motif scan");
  assert.equal(t1.showLabels, true);

  sessMod.cancelPendingSaves();
})().catch((err) => {
  console.error(err);
  process.exit(1);
});
""",
        str(STATIC_DIR),
    )
