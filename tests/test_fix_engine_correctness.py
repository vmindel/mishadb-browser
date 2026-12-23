"""Regression tests for engine correctness fixes (chromosomes, track catalog, intervals, motifs).

All tests run on synthetic temporary Misha DBs or pure Python.
"""

from __future__ import annotations

import random
import re
from pathlib import Path

import numpy as np
import pandas as pd
import pymisha as pm
import pytest
from pymisha import _r_serialize
from pymisha import intervals as pm_intervals

from misha_browser import engine as engine_mod
from misha_browser import engine_intervals as engine_intervals_mod
from misha_browser import engine_motifs as engine_motifs_mod
from misha_browser.engine import MishaEngine


def _make_db(db_dir: Path, seqs: dict[str, str]) -> Path:
    (db_dir / "tracks").mkdir(parents=True)
    (db_dir / "seq").mkdir()
    (db_dir / "chrom_sizes.txt").write_text(
        "".join(f"{c}\t{len(s)}\n" for c, s in seqs.items()), encoding="utf-8"
    )
    for chrom, seq in seqs.items():
        (db_dir / "seq" / f"{chrom}.seq").write_bytes(seq.encode())
    pm.CONFIG["multitasking"] = False
    pm.gsetroot(str(db_dir))
    return db_dir


def _random_seq(n: int, seed: int = 1) -> str:
    rng = random.Random(seed)
    return "".join(rng.choice("ACGT") for _ in range(n))


# ---------------------------------------------------------------------------
# Chromosome ordering
# ---------------------------------------------------------------------------


def _sorted(names: list[str]) -> list[str]:
    shuffled = list(names)
    random.Random(0).shuffle(shuffled)
    return sorted(shuffled, key=engine_mod._make_chrom_sort_key(shuffled))


_YEAST = [f"chr{r}" for r in "I II III IV V VI VII VIII IX X XI XII XIII XIV XV XVI".split()]


@pytest.mark.parametrize(
    "expected",
    [
        _YEAST + ["chrM"],  # sacCer3
        _YEAST + ["chrMito"],
        ["chrI", "chrII", "chrIII", "chrIV", "chrV", "chrX", "chrM"],  # ce11
        ["chr2L", "chr2R", "chr3L", "chr3R", "chr4", "chrX", "chrY", "chrM", "chrUn_CP007071v1"],  # dm6
    ],
)
def test_chrom_order(expected: list[str]):
    assert _sorted(expected) == expected


def _previous_key(chrom: str):
    """The ordering before this fix; human and mouse assemblies must keep it."""
    is_alt = any(tok in chrom.lower() for tok in ("_", "random", "un", "alt", "fix"))
    group = 1 if is_alt else 0
    m = re.match(r"^(?:chr)?(\d+)$", chrom, re.IGNORECASE)
    if m:
        return (group, int(m.group(1)), chrom)
    special = {"chrx": 1000, "x": 1000, "chry": 1001, "y": 1001, "chrm": 1002, "chrmt": 1002, "m": 1002, "mt": 1002}
    if chrom.lower() in special:
        return (group, special[chrom.lower()], chrom)
    return (group + 2, 0, chrom)


@pytest.mark.parametrize("autosomes", [22, 19])  # hg38, mm10
def test_human_mouse_order_unchanged(autosomes: int):
    names = [f"chr{i}" for i in range(1, autosomes + 1)] + ["chrX", "chrY", "chrM", "chrEBV"]
    names += [
        "chr1_KI270706v1_random",
        "chr4_GL456216_random",
        "chrUn_GL456210",
        "chrUn_KI270302v1",
        "chr1_KI270762v1_alt",
        "chr1_KN196472v1_fix",
    ]
    assert _sorted(names) == sorted(names, key=_previous_key)


def test_alt_detection_is_precise():
    for alt in ("chrUn", "chrUn_x", "chr1_random", "chr1_alt", "chr1_fix", "Un"):
        assert engine_mod._is_alt_chrom(alt), alt
    for main in ("chrTuna", "chrSun1", "chrMun", "chrFixed", "chrI"):
        assert not engine_mod._is_alt_chrom(main), main


def test_yeast_engine_default_locus_and_gene_ranking(tmp_path: Path):
    names = ["chrX", "chrM", "chrII", "chrIX", "chrI", "chrXI"]
    db = _make_db(tmp_path / "yeast", {c: "ACGT" * 500 for c in names})
    exons = pd.DataFrame(
        {"chrom": ["chrX", "chrII"], "start": [100, 100], "end": [200, 200], "geneSymbol": ["DUP", "DUP"]}
    )
    pm.gintervals_save(exons, "exons")
    eng = MishaEngine(db)
    try:
        meta = eng.get_metadata()
        assert [c["chrom"] for c in meta["chromosomes"]] == ["chrI", "chrII", "chrIX", "chrX", "chrXI", "chrM"]
        assert meta["default_locus"]["chrom"] == "chrI"
        assert eng.search_genes("DUP")[0]["chrom"] == "chrII"
    finally:
        eng.shutdown()


# ---------------------------------------------------------------------------
# Track classification on large DBs
# ---------------------------------------------------------------------------


def _make_track_zoo(db_dir: Path) -> Path:
    db = _make_db(db_dir, {"chr1": "ACGT" * 1024, "chr2": "ACGT" * 1024})
    ivs = pd.DataFrame({"chrom": ["chr1", "chr2"], "start": [0, 64], "end": [64, 128]})
    rects = pd.DataFrame(
        {"chrom1": ["chr1"], "start1": [0], "end1": [100], "chrom2": ["chr2"], "start2": [200], "end2": [300]}
    )
    points = rects.assign(end1=1, end2=201)
    for suffix in ("plain", "idx"):
        pm.gtrack_create_dense(f"dense_{suffix}", "Dense one", ivs, [1.0, 2.0], 64, 0.0)
        pm.gtrack_create_sparse(f"sparse_{suffix}", "Sparse one", ivs, [1.0, 2.0])
        pm.gtrack_2d_create(f"rects_{suffix}", "Rects", rects, [1.0])
        pm.gtrack_2d_create(f"points_{suffix}", "Points", points, [1.0])
    pm.gtrack_convert_to_indexed("dense_idx", remove_old=True)
    pm.gtrack_convert_to_indexed("sparse_idx", remove_old=True)
    pm.gtrack_2d_convert_to_indexed("rects_idx")
    pm.gtrack_2d_convert_to_indexed("points_idx")
    src = db_dir.parent / "array.tsv"
    src.write_text("chrom\tstart\tend\tc1\tc2\nchr1\t0\t10\t1\t2\nchr1\t20\t30\t3\t4\n", encoding="utf-8")
    for suffix in ("plain", "idx"):
        pm.gtrack_array_import(f"array_{suffix}", "Array", str(src))
    pm.gtrack_convert_to_indexed("array_idx", remove_old=True)
    pm.gdb_reload()
    return db


def test_track_headers_agree_with_gtrack_info(tmp_path: Path):
    _make_track_zoo(tmp_path / "zoo")
    tracks = pm.gtrack_ls()
    assert len(tracks) == 10
    for track in tracks:
        want = pm.gtrack_info(track)
        got = engine_mod._read_track_header_info((track, pm.gtrack_path(track)))
        assert got is not None, track
        assert got["type"] == want["type"], track
        assert got["dimensions"] == want["dimensions"], track
        assert got["bin_size"] == want.get("bin_size"), track
        assert got["attributes"] == {k: str(v) for k, v in want.get("attributes", {}).items()}, track


def test_large_db_metadata_matches_small_db(tmp_path: Path, monkeypatch: pytest.MonkeyPatch):
    db = _make_track_zoo(tmp_path / "zoo")
    eng = MishaEngine(db)
    try:
        small = eng.get_metadata()
    finally:
        eng.shutdown()
    assert len(small["tracks"]) == 6 and len(small["tracks_2d"]) == 4

    monkeypatch.setattr(engine_mod, "LARGE_DB_TRACK_LIMIT", 1)
    eng = MishaEngine(db)
    try:
        assert eng._track_info_cache == {}
        large = eng.get_metadata()
        assert large["tracks"] == small["tracks"]
        assert large["tracks_2d"] == small["tracks_2d"]
        assert "size_in_bytes" in eng.get_track_info("dense_plain")  # full info still on demand

        pm.gtrack_create_sparse(
            "added_later",
            "x",
            pd.DataFrame({"chrom": ["chr1"], "start": [0], "end": [10]}),
            [1.0],
        )
        reloaded = {t["name"]: t["type"] for t in eng.reload_db()["tracks"]}
        assert reloaded["added_later"] == "sparse"
    finally:
        eng.shutdown()


# ---------------------------------------------------------------------------
# Interval colour columns
# ---------------------------------------------------------------------------


def _iv_db(db_dir: Path) -> Path:
    db = _make_db(db_dir, {c: "ACGT" * 500 for c in ("chr1", "chr2", "chr3")})
    pm.gintervals_save(
        pd.DataFrame(
            {
                "chrom": ["chr1", "chr1", "chr2", "chr2"],
                "start": [10, 100, 10, 100],
                "end": [20, 110, 20, 110],
                "class": ["a", "b", "c", "d"],
                "score": [1.5, 2.5, 100.5, 200.5],
            }
        ),
        "ivs",
    )
    return db


def _make_directory_set(db: Path, name: str, monkeypatch: pytest.MonkeyPatch) -> None:
    """Rewrite a saved set as a directory ("bigset"): one R-serialized shard per chromosome.

    pymisha can read but not create these, so only the decoding of ``.meta`` is stubbed.
    """
    df = pm.gintervals_load(name)
    df["chrom"] = df["chrom"].astype(str)
    pm.gintervals_rm(name, force=True)
    set_dir = db / "tracks" / f"{name}.interv"
    set_dir.mkdir()
    for chrom, shard in df.groupby("chrom"):
        _r_serialize.write_dataframe(set_dir / chrom, shard.reset_index(drop=True))
    (set_dir / ".meta").write_bytes(b"")
    stats = df.groupby("chrom").size().reset_index(name="size")
    monkeypatch.setattr(pm_intervals, "_decode_intervals_meta", lambda _: (stats.copy(), df.iloc[:0].copy()))
    pm.gdb_reload()
    assert pm.gintervals_is_bigset(name)


@pytest.mark.parametrize("bigset", [False, True])
def test_interval_columns_stable_across_chromosomes(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch, bigset: bool
):
    db = _iv_db(tmp_path / "iv")
    if bigset:
        _make_directory_set(db, "ivs", monkeypatch)
    for first in ("chr2", "chr3"):
        eng = MishaEngine(db)
        try:
            res = {c: eng.query_intervals("ivs", c, 0, 2000) for c in (first, "chr1", "chr2", "chr3")}
            cols = res["chr1"]["columns"]
            assert all(r["columns"] == cols for r in res.values())
            by_name = {c["name"]: c for c in cols}
            assert by_name["class"]["values"] == ["a", "b", "c", "d"]
            assert by_name["score"]["lo"] < 3 and by_name["score"]["hi"] > 100
            assert [i["class"] for i in res["chr2"]["items"]] == ["c", "d"]
            assert res["chr3"]["items"] == []
        finally:
            eng.shutdown()


def test_directory_set_read_is_bounded(tmp_path: Path, monkeypatch: pytest.MonkeyPatch):
    db = _iv_db(tmp_path / "iv")
    _make_directory_set(db, "ivs", monkeypatch)
    monkeypatch.setattr(engine_intervals_mod, "INTERVAL_DESCRIBE_MAX_SHARDS", 1)
    eng = MishaEngine(db)
    try:
        # Only chr1 is read to describe the set, whichever chromosome is viewed first.
        cols = {c["name"]: c for c in eng.query_intervals("ivs", "chr2", 0, 2000)["columns"]}
        assert cols["class"]["values"] == ["a", "b"]
    finally:
        eng.shutdown()


def test_interval_columns_capped_sample_and_reload(tmp_path: Path, monkeypatch: pytest.MonkeyPatch):
    db = _iv_db(tmp_path / "iv")
    monkeypatch.setattr(engine_intervals_mod, "INTERVAL_DESCRIBE_MAX_ROWS", 3)
    df = pd.DataFrame({"x": range(100)})
    assert len(engine_mod._sample_interval_rows(df)) == 3
    pd.testing.assert_frame_equal(engine_mod._sample_interval_rows(df), engine_mod._sample_interval_rows(df))

    eng = MishaEngine(db)
    try:
        eng.query_intervals("ivs", "chr1", 0, 2000)
        pm.gintervals_rm("ivs", force=True)
        pm.gintervals_save(
            pd.DataFrame({"chrom": ["chr1"], "start": [1], "end": [5], "class": ["z"]}), "ivs"
        )
        eng.reload_db()
        assert eng.query_intervals("ivs", "chr1", 0, 2000)["columns"] == [
            {"name": "class", "kind": "cat", "values": ["z"]}
        ]
    finally:
        eng.shutdown()


# ---------------------------------------------------------------------------
# Motif hits and the 1 bp PWM path
# ---------------------------------------------------------------------------


def test_minus_strand_hits_report_match_seq(tmp_path: Path, monkeypatch: pytest.MonkeyPatch):
    seq = "C" * 100 + "GATTACA" + "C" * 100 + "TGTAATC" + "C" * 786
    eng = MishaEngine(_make_db(tmp_path / "motif", {"chr1": seq}))
    try:
        pssm_id = eng.add_pssm(fmt="iupac", content="GATTACA")[0]["id"]
        res = eng.query_pssm_hits(pssm_id, "chr1", 0, len(seq), rel_thresh=0.95)
        assert [(h["start"], h["strand"], h["seq"], h["match_seq"]) for h in res["hits"]] == [
            (100, 1, "GATTACA", "GATTACA"),
            (207, -1, "TGTAATC", "GATTACA"),
        ]
        monkeypatch.setattr(engine_motifs_mod, "MAX_PSSM_HITS_SPAN", 100)
        dens = eng.query_pssm_hits(pssm_id, "chr1", 0, len(seq), rel_thresh=0.95)
        assert dens["mode"] == "density"
        for key in ("abs_thresh", "min_score", "max_score"):
            assert dens[key] == res[key]
    finally:
        eng.shutdown()


@pytest.mark.parametrize("nan_as_zero", [False, True])
@pytest.mark.parametrize("func", ["pwm", "pwm.max"])
@pytest.mark.parametrize("strand_mode", ["both", "fwd", "rev"])
def test_pwm_1bp_fast_path_matches_vtrack(tmp_path: Path, func: str, strand_mode: str, nan_as_zero: bool):
    seq = _random_seq(150) + "N" * 20 + _random_seq(150, seed=2)
    eng = MishaEngine(_make_db(tmp_path / "pwm", {"chr1": seq}))
    try:
        rec = eng._pssms["CTCF"]
        fast = eng.query_signals(
            "chr1",
            0,
            len(seq),
            800,
            [
                {
                    "id": "p",
                    "kind": "pwm",
                    "pssm_id": "CTCF",
                    "func": func,
                    "strand_mode": strand_mode,
                    "binsize": 1,
                    "nan_as_zero": nan_as_zero,
                }
            ],
        )["tracks"][0]
        assert fast["effective_binsize"] == 1
        kwargs = {"func": func, "pssm": rec["_df"], "prior": rec["prior"], "bidirect": strand_mode == "both"}
        if strand_mode != "both":
            kwargs["strand"] = 1 if strand_mode == "fwd" else -1
        pm.gvtrack_create("vt_cmp", None, **kwargs)
        df = pm.gextract(
            engine_mod.worker.nan_to_zero_expr("vt_cmp") if nan_as_zero else "vt_cmp",
            intervals=pm.gintervals("chr1", 0, len(seq)),
            iterator=1,
            colnames=["v"],
        ).sort_values("start")
        want = engine_mod._clean_float_list(df["v"].to_numpy(dtype=np.float64))
        assert len(fast["values"]) == len(want)
        assert [v is None for v in fast["values"]] == [v is None for v in want]
        np.testing.assert_allclose(
            [v for v in fast["values"] if v is not None], [v for v in want if v is not None], rtol=1e-6
        )
    finally:
        eng.shutdown()


# ---------------------------------------------------------------------------
# gene_label_col
# ---------------------------------------------------------------------------


@pytest.mark.parametrize(
    "label_cols, expected",
    [(["name", "geneSymbol"], "geneSymbol"), (["name"], "name")],
)
def test_gene_label_field_is_consistent(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch, label_cols: list[str], expected: str
):
    db = _make_db(tmp_path / "genes", {"chr1": "ACGT" * 500})
    exons = pd.DataFrame({"chrom": ["chr1"], "start": [100], "end": [200]})
    for col in label_cols:
        exons[col] = [f"{col}_1"]
    pm.gintervals_save(exons, "exons")
    # No background index build: the first metadata response must already be right.
    monkeypatch.setattr(MishaEngine, "_start_gene_index_build", lambda self: None)
    eng = MishaEngine(db)
    try:
        assert eng.get_metadata()["gene_sets"]["label_field"] == expected
        eng._ensure_gene_index()
        assert eng.get_metadata()["gene_sets"]["label_field"] == expected

        # A failed DB switch rolls back without resetting the label.
        other = tmp_path / "other"
        _make_db(other, {"chr1": "ACGT" * 500})
        pm.gsetroot(str(db))
        real = eng._read_genome_name

        def _fail_once() -> str:
            monkeypatch.setattr(eng, "_read_genome_name", real)
            raise RuntimeError("boom")

        monkeypatch.setattr(eng, "_read_genome_name", _fail_once)
        with pytest.raises(ValueError):
            eng.switch_db(other)
        assert eng.get_export_context()["gene_label_col"] == expected
    finally:
        eng.shutdown()
