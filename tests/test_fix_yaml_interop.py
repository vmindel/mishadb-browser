"""Regression tests for misha.browser YAML import/export robustness (fake engine, no DB)."""

from __future__ import annotations

import json
import re
import threading

import pytest
import yaml

from misha_browser.engine import StaleRequestError
from misha_browser.yaml_interop import (
    export_misha_browser_yaml,
    import_misha_browser_yaml,
    r_color_to_hex,
)

HEX6 = re.compile(r"^#[0-9a-fA-F]{6}$")


class FakeEngine:
    def __init__(self):
        self._lock = threading.RLock()
        self._track_names = ["sig.a", "sig.b"]
        self._interval_names = ["ivs"]
        self.exons_set = "intervs.global.exon"
        self.chrom_sizes = {"chr1": 100_000}
        self.genome_name = "fake"
        self.db_path = "/fake/db"

    def resolve_chrom(self, chrom):
        return chrom if chrom in self.chrom_sizes else None

    def clamp_region(self, chrom, start, end):
        return chrom, max(0, start), min(end, self.chrom_sizes[chrom])

    def parse_locus(self, query):
        return None

    def search_genes(self, query, limit=20):
        return [{"type": "gene", "chrom": "chr1", "start": 100, "end": 900, "gene_start": 200, "gene_end": 800}]


def _import(text, engine=None):
    result = import_misha_browser_yaml(text, engine or FakeEngine())
    json.dumps(result, allow_nan=False)  # the HTTP response must be serializable
    return result


def _export(session):
    return export_misha_browser_yaml(session, db_path="/fake/db", genome="fake")


# -- default vtrack func ------------------------------------------------------


def test_default_func_is_the_same_top_level_and_inline():
    session = _import(
        """
vtracks:
  - {name: top, src: sig.a}
panels:
  - name: p
    tracks:
      - top
      - {name: inline, src: sig.b}
      - sig.a
"""
    )["session"]
    assert session["vtracks"][0]["func"] == "sum"
    funcs = {t["label"]: t["func"] for t in session["tracks"] if t["kind"] == "track"}
    # A raw track name is not a vtrack: it stays a plain average over the bin.
    assert funcs == {"inline": "sum", "sig.a": "avg"}


@pytest.mark.parametrize("func", [None, "avg", "max"])
def test_export_import_keeps_vtrack_func(func):
    vt = {"name": "v", "src": "sig.a"}
    if func:
        vt["func"] = func
    out = _export({"vtracks": [vt], "tracks": []})
    assert _import(out)["session"]["vtracks"][0]["func"] == (func or "avg")


# -- export validation --------------------------------------------------------


@pytest.mark.parametrize(
    "session",
    [
        ["not", "a", "session"],
        {"locus": [1, 2]},
        {"locus": {"start": "abc"}},
        {"locus": {"end": float("inf")}},
        {"tracks": "abc"},
        {"tracks": {"kind": "genes"}},
        {"tracks": ["sig.a"]},
        {"tracks": [None]},
        {"vtracks": [3]},
        {"vtracks": 3},
        {"vtracks": [{"name": "v", "src": "sig.a", "sshift": [1]}]},
        {"vtracks": [{"name": "k", "func": "kmer.frac", "strand": "plus"}]},
        {"tracks": [{"kind": "track", "track": "sig.a", "smoothWindow": "wide"}]},
        {"tracks": [{"kind": "track", "track": "sig.a", "eshift": float("inf")}]},
        {"tracks": [{"kind": "track", "track": "sig.a", "hlines": 5}]},
        {"tracks": [{"kind": "track", "track": "sig.a", "scaleMode": "fixed", "yMin": [0], "yMax": 1}]},
        {"tracks": [{"kind": "heatmap", "tracks": "sig.a"}]},
    ],
)
def test_export_malformed_session_raises_value_error(session):
    with pytest.raises(ValueError):
        _export(session)


def test_export_tolerates_cosmetic_junk():
    out = _export(
        {
            "tracks": [
                {
                    "kind": "track",
                    "track": "sig.a",
                    "label": 7,
                    "height": "tall",
                    "hlines": [{"stat": "quantile", "q": None}, {"y": "nope"}, "junk"],
                },
                {"kind": "interval", "intervalName": "ivs", "label": 12, "height": [1]},
            ]
        }
    )
    panels = yaml.safe_load(out)["panels"]
    assert [p["name"] for p in panels] == ["7", "12"]
    assert [h["q"] for h in panels[0]["hlines"]] == [0.95]


# -- per-item coercion on import ----------------------------------------------


@pytest.mark.parametrize("bad", ["abc", ".inf", ".nan", "[1]", "{a: 1}", "true"])
def test_bad_shift_does_not_abort_import(bad):
    result = _import(
        f"""
vtracks:
  - {{name: v, src: sig.a, sshift: {bad}, eshift: 50}}
  - {{name: w, src: sig.b, iterator: {{sshift: -10, eshift: {bad}}}}}
  - {{name: k, func: kmer.frac, params: {{kmer: CG, strand: {bad}}}}}
panels:
  - name: p
    tracks: [{{name: i, src: sig.a, sshift: {bad}, eshift: 5}}]
  - name: hm
    x_mishadb_kind: heatmap
    x_mishadb_hm_sshift: {bad}
    tracks: [sig.a]
"""
    )
    vts = {v["name"]: v for v in result["session"]["vtracks"]}
    assert (vts["v"]["sshift"], vts["v"]["eshift"]) == (0, 50)
    assert (vts["w"]["sshift"], vts["w"]["eshift"]) == (-10, 0)
    assert vts["k"]["strand"] is None
    inline, heatmap = result["session"]["tracks"]
    assert (inline["sshift"], inline["eshift"]) == (0, 5)
    assert heatmap["sshift"] == 0
    assert sum("invalid integer" in w for w in result["warnings"]) == 5


def test_other_bad_numbers_and_shapes_fail_soft():
    result = _import(
        """
plot: {extraction_mode: fixed, iterator: .inf}
start: {coords: {chrom: chr1, start: .inf, end: 10}}
colors: [red]
vtracks:
  - just-a-string
  - {name: v, src: sig.a, func: quantile, params: .nan}
panels:
  - 17
  - {name: scalar_tracks, tracks: 5}
  - {name: dict_tracks, tracks: {a: 1}}
  - name: p
    height: 1.0e+308
    iterator: "²"
    smooth_window: .inf
    transforms: 7
    hlines:
      - {y: .nan}
      - {stat: quantile, q: .inf}
    ylim: [0, .inf]
    tracks: [sig.a]
  - name: q
    transforms: [{type: smooth, window: .inf}]
    hlines: 3
    tracks: [sig.b]
  - {name: g, type: annotation, height: 1.0e+308}
vlines: 3
"""
    )
    session, warnings = result["session"], "\n".join(result["warnings"])
    assert session["locus"] is None
    assert session["vtracks"][0]["params"] is None
    assert [t["kind"] for t in session["tracks"]] == ["track", "track", "genes"]
    first, second = session["tracks"][:2]
    assert first["binsize"] == "auto"
    assert first["hlines"] == [{"color": "#94a3b8", "linetype": "dashed", "stat": "quantile", "q": 0.95}]
    assert second["smoothWindow"] == 10
    for needle in ("plot.iterator", "start coordinates", "not a mapping", "params", "'scalar_tracks' tracks",
                   "'dict_tracks' tracks", "transforms", "hlines", "smooth_window", "ylim", "1 vlines"):
        assert needle in warnings, needle


@pytest.mark.parametrize("section", ["vtracks", "panels"])
def test_scalar_sections_are_ignored_with_warning(section):
    result = _import(f"{section}: 5\n")
    assert result["session"]["tracks"] == []
    assert any(section in w for w in result["warnings"])


def test_bad_span_bp_falls_back_to_gene_span():
    result = _import("start: {gene: Sox2, span_bp: .inf}\n")
    assert result["session"]["locus"] == {"chrom": "chr1", "start": 100, "end": 900}
    assert any("span_bp" in w for w in result["warnings"])


def test_unparseable_yaml_is_a_value_error():
    with pytest.raises(ValueError):
        _import("a: !!timestamp nonsense\n")


# -- catalog snapshot under the engine lock -------------------------------------


class _DepthLock:
    depth = 0

    def __enter__(self):
        self.depth += 1
        return self

    def __exit__(self, *exc):
        self.depth -= 1
        return False


class LockCheckingEngine(FakeEngine):
    _CATALOG = {"_track_names", "_interval_names", "exons_set", "chrom_sizes", "genome_name", "db_path"}
    checking = False

    def __init__(self):
        super().__init__()
        self._lock = _DepthLock()
        self.reads: list[str] = []
        self.checking = True

    def __getattribute__(self, name):
        if name in LockCheckingEngine._CATALOG and object.__getattribute__(self, "checking"):
            assert object.__getattribute__(self, "_lock").depth > 0, f"{name} read without the lock"
            object.__getattribute__(self, "reads").append(name)
        return object.__getattribute__(self, name)

    def clamp_region(self, chrom, start, end):
        return chrom, max(0, start), min(end, 100_000)  # MishaEngine's version locks itself

    def search_genes(self, query, limit=20):
        # Holding engine._lock here would invert the gene-index lock order.
        assert self._lock.depth == 0
        return super().search_genes(query, limit)


def test_catalog_is_read_once_under_the_lock():
    engine = LockCheckingEngine()
    result = _import(
        """
start: {gene: Sox2, span_bp: 4000}
panels:
  - {name: g, type: annotation}
  - {name: p, tracks: [sig.a]}
""",
        engine,
    )
    assert sorted(engine.reads) == sorted(LockCheckingEngine._CATALOG)
    assert [t["kind"] for t in result["session"]["tracks"]] == ["genes", "track"]


def test_engine_without_lock_and_stale_gene_search():
    engine = FakeEngine()
    del engine._lock

    def stale(query, limit=20):
        raise StaleRequestError("reloaded")

    engine.search_genes = stale
    result = _import("start: {gene: Sox2}\npanels: [{tracks: [sig.a]}]\n", engine)
    assert result["session"]["locus"] is None
    assert len(result["session"]["tracks"]) == 1
    assert any("DB changed" in w for w in result["warnings"])


# -- colours ------------------------------------------------------------------


@pytest.mark.parametrize(
    "color, expected",
    [
        ("#123456", "#123456"),
        ("#AbC", "#AAbbCC"),
        ("#11223344", "#112233"),
        ("navy", "#1e3a8a"),
        ("SteelBlue", "#4682b4"),
        ("steelblue4", "#36648b"),
        ("orchid3", "#cd69c9"),
        ("slategray", "#708090"),
        ("aliceblue", "#f0f8ff"),
        ("crimson", "#dc143c"),
        ("grey0", "#000000"),
        ("gray100", "#ffffff"),
        ("grey50", "#808080"),
    ],
)
def test_color_mapping(color, expected):
    warnings: list[str] = []
    assert r_color_to_hex(color, warnings=warnings) == expected
    assert warnings == []


@pytest.mark.parametrize("color", ["notacolor", "#12345", "#1234567", "gray101", "steelblue9", 4, ["red"]])
def test_unrecognised_color_is_neutral_and_reported_once(color):
    warnings: list[str] = []
    for _ in range(2):
        assert r_color_to_hex(color, "#000000", warnings) == "#94a3b8"
    assert len(warnings) == 1


def test_missing_color_uses_fallback_silently():
    warnings: list[str] = []
    assert r_color_to_hex(None, "#010203", warnings) == "#010203"
    assert r_color_to_hex("  ", "#010203", warnings) == "#010203"
    assert warnings == []


def test_every_imported_color_is_six_digit_hex():
    result = _import(
        """
colors: {sig.a: dodgerblue4}
panels:
  - {name: g, type: annotation, color: mystery}
  - {name: i, type: intervals, intervals: ivs, color: "#f00"}
  - {name: p, tracks: [sig.a], hlines: [{y: 1, color: "#00000080"}]}
  - {name: q, tracks: [sig.b], color: rebeccapurple}
"""
    )
    tracks = result["session"]["tracks"]
    colors = [t["color"] for t in tracks] + [h["color"] for t in tracks for h in t.get("hlines", [])]
    assert len(colors) == 5 and all(HEX6.match(c) for c in colors), colors
    assert any("mystery" in w for w in result["warnings"])
    assert any("rebeccapurple" in w for w in result["warnings"])
