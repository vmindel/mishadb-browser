"""Single-file interval sets are parsed once, off the engine lock (plus two related fixes).

All tests run on synthetic temporary Misha DBs.
"""

from __future__ import annotations

import json
import random
import threading
import time
from pathlib import Path

import numpy as np
import pandas as pd
import pymisha as pm
import pytest
from pymisha import _r_serialize

from misha_browser import engine_intervalsets as store_mod
from misha_browser.engine import MishaEngine

CHROMS = ("chr1", "chr2", "chr3")
CHROM_LEN = 20_000


def _make_db(db_dir: Path) -> Path:
    (db_dir / "tracks").mkdir(parents=True)
    (db_dir / "seq").mkdir()
    (db_dir / "chrom_sizes.txt").write_text(
        "".join(f"{c}\t{CHROM_LEN}\n" for c in CHROMS), encoding="utf-8"
    )
    for chrom in CHROMS:
        (db_dir / "seq" / f"{chrom}.seq").write_bytes(b"ACGT" * (CHROM_LEN // 4))
    pm.CONFIG["multitasking"] = False
    pm.gsetroot(str(db_dir))
    return db_dir


def _rows(n: int = 600, seed: int = 0, names: tuple[str, ...] = CHROMS) -> pd.DataFrame:
    """Unsorted rows with many tied starts, and a column of every kind."""
    rng = random.Random(seed)
    recs = []
    for i in range(n):
        start = rng.randrange(0, 40) * 400
        recs.append(
            {
                "chrom": rng.choice(names),
                "start": start,
                "end": start + rng.randrange(1, 6) * 100,
                "strand": rng.choice((-1, 0, 1)),
                "class": rng.choice(("LINE", "SINE", "LTR")),
                "name": f"item{i}",
                "score": rng.choice((0.5, 1.5, np.nan, float(i))),
                "rank": i % 5,
                "count": i * 1000,
            }
        )
    return pd.DataFrame(recs)


def _save_set(db: Path, name: str, df: pd.DataFrame) -> Path:
    """Register a set, then rewrite its file so that the given row order is what is stored."""
    pm.gsetroot(str(db))
    pm.gintervals_save(df.assign(chrom=df["chrom"].map(lambda c: c if c.startswith("chr") else f"chr{c}")), name)
    path = db / "tracks" / f"{name}.interv"
    _r_serialize.write_dataframe(path, df.reset_index(drop=True))
    return path


def _exons(seed: int = 3) -> pd.DataFrame:
    rng = random.Random(seed)
    recs = []
    for i in range(400):
        start = rng.randrange(0, 60) * 300
        recs.append(
            {
                "chrom": rng.choice(CHROMS),
                "start": start,
                "end": start + rng.choice((100, 200)),
                "strand": rng.choice((-1, 1)),
                # some exons are nameless: they are labelled by their row number
                "name": rng.choice(("", f"tx{rng.randrange(30)}", f"tx{rng.randrange(30)};tx{i % 7}")),
                "geneName": rng.choice(("", "Gata1", "gata1", f"Gene{rng.randrange(12)}")),
            }
        )
    return pd.DataFrame(recs)


@pytest.fixture
def db(tmp_path: Path) -> Path:
    db = _make_db(tmp_path / "db")
    _save_set(db, "ivs", _rows())
    _save_set(db, "other", _rows(seed=1))
    return db


@pytest.fixture
def engines():
    made: list[MishaEngine] = []

    def make(path: Path, **kwargs) -> MishaEngine:
        made.append(MishaEngine(path, **kwargs))
        return made[-1]

    yield make
    for eng in made:
        eng.shutdown()


def _per_chrom_engine(engines, db: Path, monkeypatch) -> MishaEngine:
    """An engine that reads every chromosome with pm.gintervals_load, as before the store."""
    eng = engines(db)
    monkeypatch.setattr(eng, "_get_interval_set", lambda name: None)
    return eng


def _answers(eng: MishaEngine, name: str = "ivs") -> str:
    out = []
    for chrom in CHROMS:
        for start, end in ((0, CHROM_LEN), (1000, 3000), (4000, 4001), (19_000, 20_000)):
            out.append(eng.query_intervals(name, chrom, start, end))
    return json.dumps(out, allow_nan=False)


class _CountingReader:
    """Wraps the file reader; optionally holds the first read until released."""

    def __init__(self, monkeypatch, *, hold_first: bool = False):
        self.paths: list[str] = []
        self.entered = threading.Event()
        self.release = threading.Event()
        if not hold_first:
            self.release.set()
        real = store_mod._read_set_file

        def read(path: str):
            self.paths.append(path)
            first = len(self.paths) == 1
            df = real(path)
            if first:
                self.entered.set()
                assert self.release.wait(20), "reader never released"
            return df

        monkeypatch.setattr(store_mod, "_read_set_file", read)

    def count(self, name: str = "ivs") -> int:
        return sum(1 for p in self.paths if p.endswith(f"/{name}.interv"))


class _Call(threading.Thread):
    def __init__(self, fn, *args):
        super().__init__(daemon=True)
        self.fn, self.args = fn, args
        self.result = None
        self.error: BaseException | None = None
        self.start()

    def run(self):
        try:
            self.result = self.fn(*self.args)
        except BaseException as exc:  # surfaced by get()
            self.error = exc

    def get(self, timeout: float = 20.0):
        self.join(timeout)
        assert not self.is_alive(), "call did not finish (deadlock?)"
        if self.error is not None:
            raise self.error
        return self.result


def _count_name_loads(monkeypatch) -> list[tuple[str, str | None]]:
    """Public loads of a set by name (the store only ever passes pymisha a DataFrame)."""
    calls: list[tuple[str, str | None]] = []
    real = pm.gintervals_load

    def load(intervals_set, chrom=None, *args, **kwargs):
        if isinstance(intervals_set, str):
            calls.append((intervals_set, chrom))
        return real(intervals_set, chrom, *args, **kwargs)

    monkeypatch.setattr(pm, "gintervals_load", load)
    return calls


def test_single_file_set_is_read_once_and_matches_per_chromosome_path(db, engines, monkeypatch):
    expected = _answers(_per_chrom_engine(engines, db, monkeypatch))
    reader = _CountingReader(monkeypatch)
    eng = engines(db)
    loads = _count_name_loads(monkeypatch)

    assert _answers(eng) == expected
    assert _answers(eng) == expected
    assert reader.count() == 1
    assert loads == []  # the whole set was never loaded under the lock
    assert not eng._iv_cache  # the store is the only owner of the rows

    for chrom in CHROMS:
        got = eng._load_set_rows("ivs", chrom)
        want = pm.gintervals_load("ivs", chrom=chrom)
        assert list(got.columns) == list(want.columns)
        for col in want.columns:  # file order, same values (dtypes are compacted)
            assert got[col].astype(object).equals(want[col].astype(object)), col
    whole = eng._load_set_rows("ivs")
    want = pm.gintervals_load("ivs")
    assert whole["name"].tolist() == want["name"].tolist()
    assert reader.count() == 1


def test_chromosome_aliases_in_the_file(db, engines, monkeypatch):
    _save_set(db, "aliased", _rows(seed=5, names=("1", "chr1", "2", "chr3")))
    expected = _answers(_per_chrom_engine(engines, db, monkeypatch), "aliased")
    reader = _CountingReader(monkeypatch)
    assert _answers(engines(db), "aliased") == expected
    assert reader.count("aliased") == 1


def test_byte_budget_evicts_whole_sets(db, engines, monkeypatch):
    probe = engines(db)
    _answers(probe, "ivs")
    _answers(probe, "other")
    sizes = {n: s.nbytes for n, s in probe._iv_sets.items()}
    assert probe._iv_sets_bytes == sum(sizes.values())
    piece = probe._iv_sets["ivs"].entry("chr1")["df"]
    assert probe._iv_sets["ivs"].nbytes > piece.memory_usage(deep=True).sum()

    reader = _CountingReader(monkeypatch)
    eng = engines(db, interval_set_cache_bytes=sum(sizes.values()) - 1)
    eng.query_intervals("ivs", "chr1", 0, 100)
    eng.query_intervals("other", "chr1", 0, 100)
    assert list(eng._iv_sets) == ["other"]
    assert eng._iv_sets_bytes == eng._iv_sets["other"].nbytes <= eng._iv_sets_max_bytes
    eng.query_intervals("other", "chr2", 0, 100)
    assert reader.count("other") == 1
    eng.query_intervals("ivs", "chr2", 0, 100)
    assert reader.count("ivs") == 2
    assert list(eng._iv_sets) == ["ivs"]


@pytest.mark.parametrize("budget", [0, 1000])
def test_set_over_the_budget_is_served_per_chromosome(db, engines, monkeypatch, budget):
    expected = _answers(_per_chrom_engine(engines, db, monkeypatch))
    reader = _CountingReader(monkeypatch)
    eng = engines(db, interval_set_cache_bytes=budget)
    assert _answers(eng) == expected
    assert not eng._iv_sets and eng._iv_sets_bytes == 0
    assert set(eng._iv_cache) == {("ivs", c) for c in CHROMS}
    reads = reader.count()
    assert _answers(eng) == expected  # cached chromosomes are not read again
    assert reader.count() == reads == len(CHROMS)


def test_catalog_change_invalidates(db, engines, monkeypatch):
    reader = _CountingReader(monkeypatch)
    eng = engines(db)
    before = eng.query_intervals("ivs", "chr1", 0, CHROM_LEN)["total"]

    path = db / "tracks" / "ivs.interv"
    _r_serialize.write_dataframe(path, _rows(n=30, seed=9))
    assert eng.query_intervals("ivs", "chr1", 0, CHROM_LEN)["total"] == before  # cached
    eng.reload_db()
    assert not eng._iv_sets and eng._iv_sets_bytes == 0
    after = eng.query_intervals("ivs", "chr1", 0, CHROM_LEN)["total"]
    assert after == len(_rows(n=30, seed=9).query("chrom == 'chr1'")) != before
    assert reader.count() == 2


def test_concurrent_first_requests_share_one_read(db, engines, monkeypatch):
    reference = _per_chrom_engine(engines, db, monkeypatch)
    expected = {c: reference.query_intervals("ivs", c, 0, CHROM_LEN) for c in CHROMS}
    eng = engines(db)
    reader = _CountingReader(monkeypatch, hold_first=True)

    calls = [_Call(eng.query_intervals, "ivs", c, 0, CHROM_LEN) for c in CHROMS * 2]
    assert reader.entered.wait(20)
    # The read holds no engine lock: other queries run while it is in progress.
    assert _Call(eng.query_sequence, "chr1", 0, 100).get()["sequence"].startswith("ACGT")
    time.sleep(0.3)  # let the other requests reach the pending read
    reader.release.set()
    for call, chrom in zip(calls, CHROMS * 2):
        assert call.get() == expected[chrom]
    assert reader.count() == 1
    assert not eng._iv_flights


def test_caller_holding_the_engine_lock_does_not_wait(db, engines, monkeypatch):
    eng = engines(db)
    reader = _CountingReader(monkeypatch, hold_first=True)
    pending = _Call(eng.query_intervals, "ivs", "chr1", 0, CHROM_LEN)
    assert reader.entered.wait(20)

    def under_lock():
        with eng._lock:
            return eng.query_intervals("ivs", "chr1", 0, CHROM_LEN)

    nested = _Call(under_lock).get()  # waiting for the pending read would deadlock
    reader.release.set()
    assert pending.get() == nested


def test_nothing_stale_is_cached_when_the_db_switches_mid_read(db, tmp_path, engines, monkeypatch):
    db2 = _make_db(tmp_path / "db2")
    _save_set(db2, "ivs", _rows(n=40, seed=7))
    pm.gsetroot(str(db))
    eng = engines(db, allow_runtime_db_switch=True)
    reader = _CountingReader(monkeypatch, hold_first=True)

    pending = _Call(eng.query_intervals, "ivs", "chr1", 0, CHROM_LEN)
    assert reader.entered.wait(20)
    _Call(eng.switch_db, str(db2)).get()  # not blocked by the read
    reader.release.set()

    want = len(_rows(n=40, seed=7).query("chrom == 'chr1'"))
    assert pending.get()["total"] == want
    assert reader.paths == [str(db / "tracks" / "ivs.interv"), str(db2 / "tracks" / "ivs.interv")]
    assert eng._iv_sets["ivs"].version == eng._catalog_version
    assert eng.query_intervals("ivs", "chr1", 0, CHROM_LEN)["total"] == want


@pytest.mark.parametrize("broken", ["signature", "result", "chrom_codes"])
def test_unusable_private_reader_falls_back_to_public_load(db, engines, monkeypatch, broken):
    expected = _answers(_per_chrom_engine(engines, db, monkeypatch))
    real = store_mod._read_set_file

    def reader(path):
        if broken == "signature":
            raise TypeError("unexpected keyword argument")
        if broken == "result":
            return {"table": real(path)}
        df = real(path)
        return df.assign(chrom=df["chrom"].astype("category").cat.codes + 1)

    monkeypatch.setattr(store_mod, "_read_set_file", reader)
    eng = engines(db)
    loads = _count_name_loads(monkeypatch)
    assert _answers(eng) == expected
    assert loads == [("ivs", None)]  # one whole load, then served from the store


def test_failed_read_reaches_every_waiter_and_is_retried(db, engines, monkeypatch):
    eng = engines(db)
    path = db / "tracks" / "ivs.interv"
    good = path.read_bytes()
    path.write_bytes(b"not an R object")
    with pytest.raises(Exception):
        eng.query_intervals("ivs", "chr1", 0, 100)
    assert not eng._iv_flights and not eng._iv_sets
    path.write_bytes(good)
    assert eng.query_intervals("ivs", "chr1", 0, CHROM_LEN)["total"] > 0


def test_genes_and_gene_index_share_one_exon_read(db, engines, monkeypatch):
    _save_set(db, "exons", _exons())
    reference = _per_chrom_engine(engines, db, monkeypatch)

    def genes(eng):
        out = [eng.query_genes(c, 0, CHROM_LEN, collapse_isoforms=flag) for c in CHROMS for flag in (True, False)]
        return json.dumps([out, eng._ensure_gene_index(), eng.get_metadata()["default_locus"]])

    reference._ensure_gene_index()  # let the startup build finish, then redo it without the store
    reference._gene_index = None
    expected = genes(reference)
    assert '"exon_' in expected  # row-numbered names depend on the file order
    reader = _CountingReader(monkeypatch)
    eng = engines(db)
    loads = _count_name_loads(monkeypatch)
    assert genes(eng) == expected
    assert reader.count("exons") == 1
    assert [name for name, _ in loads if name == "exons"] == []


def test_2d_set_is_still_rejected(db, engines):
    pm.gintervals_save(
        pd.DataFrame(
            {"chrom1": ["chr1"], "start1": [0], "end1": [10], "chrom2": ["chr2"], "start2": [0], "end2": [10]}
        ),
        "pairs",
    )
    eng = engines(db)
    with pytest.raises(ValueError, match="not a 1D interval set"):
        eng.query_intervals("pairs", "chr1", 0, 100)
    with pytest.raises(ValueError, match="not found"):
        eng.query_intervals("nope", "chr1", 0, 100)


# ---------------------------------------------------------------------------
# A bad length on one 2D track
# ---------------------------------------------------------------------------


class _Toy2D:
    seq_len = 128
    bin_size = 1
    out_window = 64
    stride = 64
    batch_size = 16
    track_names = ["cuts_1d"]
    cache_key = "toy2d_iv"
    rc_average = False
    device = "cpu"
    vplot_len_min = 40
    vplot_len_step = 4
    vplot_n_len_bins = 64

    def score(self, codes, heads=None):
        return {"cuts_1d": np.zeros((np.asarray(codes).shape[0], 64), dtype=np.float32)}

    def predict_2d_vplot(self, x_ohe, **kwargs):
        b = np.asarray(x_ohe).shape[0]
        return {k: np.ones((b, 64, 64), dtype=np.float32) for k in ("left", "right")}


@pytest.mark.parametrize("key", ["min_len", "max_len"])
@pytest.mark.parametrize("value", ["abc", [1], float("inf")])
def test_bad_length_only_fails_its_own_2d_track(db, engines, key, value):
    eng = engines(db, initial_models={"toy": _Toy2D()})
    good = {"id": "ok", "model_alias": "toy"}
    out = eng.query_model_2d("chr1", 1024, 1152, [{"id": "bad", "model_alias": "toy", key: value}, good])
    bad, ok = out["tracks"]
    assert bad["id"] == "bad" and "min_len/max_len" in bad["error"]
    assert ok["id"] == "ok" and "error" not in ok and ok["max_val"] > 0


# ---------------------------------------------------------------------------
# unload_dataset when the catalog cannot be reloaded
# ---------------------------------------------------------------------------


@pytest.mark.parametrize("rebuild", [False, True])
def test_unload_reports_a_catalog_reload_failure(db, tmp_path, engines, monkeypatch, rebuild):
    ds = tmp_path / "ds"
    (ds / "tracks").mkdir(parents=True)
    (ds / "chrom_sizes.txt").write_text((db / "chrom_sizes.txt").read_text(), encoding="utf-8")
    eng = engines(db, allow_runtime_db_switch=True)
    eng.load_dataset(str(ds))
    eng.query_intervals("ivs", "chr1", 0, 100)
    tracks, names, version = eng._track_names, eng._interval_names, eng._catalog_version

    if rebuild:

        def broken_unload(_path):
            raise RuntimeError("no unload")

        monkeypatch.setattr(pm, "gdataset_unload", broken_unload, raising=False)

    def torn_reload():
        eng._track_names = ["half.loaded"]
        raise RuntimeError("catalog boom")

    monkeypatch.setattr(eng, "_load_catalog_locked", torn_reload)
    with pytest.raises(ValueError, match="failed to refresh catalog: catalog boom"):
        eng.unload_dataset(str(ds))

    assert eng.datasets == []  # the dataset is no longer mounted
    assert eng._track_names == tracks and eng._interval_names == names  # not half-loaded
    assert eng._catalog_version > version
    assert not eng._iv_sets


def test_metadata_waits_for_the_exon_read_without_the_engine_lock(db, engines, monkeypatch):
    _save_set(db, "exons", _exons())
    reader = _CountingReader(monkeypatch, hold_first=True)
    eng = engines(db)  # the startup gene-index build is now reading the exons
    assert reader.entered.wait(20)
    meta = _Call(eng.get_metadata)
    time.sleep(0.2)
    assert meta.is_alive()
    assert _Call(eng.query_sequence, "chr1", 0, 100).get()["sequence"]
    reader.release.set()
    assert meta.get()["default_locus"]["chrom"] == "chr1"
    assert reader.count("exons") == 1
