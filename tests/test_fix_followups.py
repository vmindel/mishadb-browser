"""Follow-up fixes: heavy-query timeout flag, dialog text, Hi-C p95, locus and session-apply safety."""

from __future__ import annotations

import shutil
import subprocess
from pathlib import Path

import pytest
from test_fix_frontend import APP_JS, _run_node

from misha_browser import cli
from misha_browser.server import create_app

STATIC_DIR = APP_JS.parent


def _build_db(db_dir: Path) -> Path:
    (db_dir / "tracks").mkdir(parents=True, exist_ok=True)
    (db_dir / "seq").mkdir(parents=True, exist_ok=True)
    (db_dir / "chrom_sizes.txt").write_text("chr1\t4096\n", encoding="utf-8")
    (db_dir / "seq" / "chr1.seq").write_bytes(b"ACGT" * 1024)
    (db_dir / "genome_info.yaml").write_text("name: followup_syn\n", encoding="utf-8")
    return db_dir


# ---------------------------------------------------------------------------
# --heavy-query-timeout
# ---------------------------------------------------------------------------


@pytest.mark.parametrize(
    "argv, expected",
    [([], 300.0), (["--heavy-query-timeout", "45"], 45.0), (["--heavy-query-timeout", "0.5"], 0.5),
     (["--heavy-query-timeout", "0"], 0.0)],
)
def test_cli_passes_heavy_query_timeout_to_create_app(tmp_path: Path, monkeypatch, argv, expected):
    seen: dict = {}
    monkeypatch.delenv("MISHA_BROWSER_TOKEN", raising=False)
    monkeypatch.setattr(cli, "create_app", lambda **kwargs: seen.update(kwargs) or object())
    monkeypatch.setattr(cli.uvicorn, "run", lambda *_a, **_k: None)
    cli.main(["--db", str(_build_db(tmp_path / "db")), "--no-open", *argv])
    assert seen["heavy_query_timeout"] == expected


@pytest.mark.parametrize("bad", ["-1", "nan", "inf", "1e300", "soon", ""])
def test_cli_rejects_bad_heavy_query_timeout(bad: str, capsys):
    with pytest.raises(SystemExit):
        cli.parse_args([f"--heavy-query-timeout={bad}"])
    assert "Invalid --heavy-query-timeout" in capsys.readouterr().err


@pytest.mark.parametrize(
    "kwargs, expected",
    [({}, 300.0), ({"heavy_query_timeout": 45}, 45.0), ({"heavy_query_timeout": 0}, None),
     ({"heavy_query_timeout": None}, None)],
)
def test_create_app_hands_heavy_query_timeout_to_the_engine(tmp_path: Path, kwargs, expected):
    app = create_app(_build_db(tmp_path / "db"), **kwargs)
    try:
        assert app.state.engine.heavy_query_timeout == expected
    finally:
        app.state.engine.shutdown()


# ---------------------------------------------------------------------------
# "Add ML model" text
# ---------------------------------------------------------------------------


def test_load_model_entry_points_name_every_runtime_adapter_family():
    html = (STATIC_DIR / "index.html").read_text(encoding="utf-8")
    for anchor in ('id="btn-open-model"', 'id="btn-load-model-sidebar"'):
        button = html[html.index(anchor):].split("</button>", 1)[0]
        for family in ("CutHeadV4", "Cherimoya", "AlphaGenome"):
            assert family in button, f"{anchor} does not mention {family}"


# ---------------------------------------------------------------------------
# Hi-C colour scale on diverging maps
# ---------------------------------------------------------------------------

HIC_HARNESS = r"""
const fs = require("fs");
const vm = require("vm");
const assert = require("assert");

const win = { devicePixelRatio: 1 };
const texts = [];
const ctx2d = new Proxy({}, {
  get(target, key) {
    if (key in target) return target[key];
    if (key === "fillText") return (t) => texts.push(String(t));
    if (key === "measureText") return (s) => ({ width: String(s).length * 6 });
    if (key === "createImageData") return (w, h) => ({ data: new Uint8ClampedArray(w * h * 4) });
    return () => {};
  },
});
const canvas = () => ({ width: 0, height: 0, getContext: () => ctx2d,
                        getBoundingClientRect: () => ({ width: 300, height: 120 }) });
vm.runInNewContext(fs.readFileSync(process.argv[1], "utf8"), {
  window: win, document: { createElement: canvas },
});
const R = win.MishaRenderer;

// Upper end of the colour bar: the second number after the track tag.
function scaleTop(data, cfg) {
  texts.length = 0;
  R.drawHicTrack(canvas(), 0, 400000, cfg, data, "dark", null, null, null, {});
  const at = texts.findIndex((t) => t.startsWith("\u0394 Hi-C"));
  assert.ok(at >= 0, `no legend in ${texts}`);
  return Number(texts[at + 2]);
}

// 40 bins: magnitudes 1..210 with alternating sign, then exact zeros and nulls (both ignored).
const tri = [];
for (let k = 1; k <= 210; k++) tri.push(k % 2 ? -k : k);
while (tri.length < 700) tri.push(0);
while (tri.length < 820) tri.push(null);
const data = {
  n_bins: 40, bin_size: 10000, grid_start: 0, tri_values: tri, is_diff: true,
  min: -209, max: 210, p95: 5, p98: 8, abs_p98: 205.82, max_abs: 210, count: 700,
};
const near = (got, want) => assert.ok(Math.abs(got - want) <= 0.6, `${got} != ${want}`);

near(scaleTop(data, { scaleMode: "p98" }), 205.82);
near(scaleTop(data, {}), 205.82);
near(scaleTop(data, { scaleMode: "p95" }), 199.55); // numpy percentile(1..210, 95)
near(scaleTop(data, { scaleMode: "p95" }), 199.55); // redraw, from the cache
near(scaleTop(data, { scaleMode: "p95", contrast: 2 }), 199.55 / 2);
near(scaleTop(data, { scaleMode: "minmax" }), 210);
near(scaleTop(data, { scaleMode: "fixed", yMin: -3, yMax: 3 }), 3);
// Never above the server's 98th percentile.
near(scaleTop({ ...data, _absP95: undefined, abs_p98: 50 }, { scaleMode: "p95" }), 50);
// All-zero map: falls back to the server's floor instead of failing.
const flat = { ...data, _absP95: undefined, tri_values: new Array(820).fill(0), abs_p98: 1e-6, max_abs: 0 };
assert.ok(scaleTop(flat, { scaleMode: "p95" }) <= 1e-5);
console.log("HIC_OK");
"""


def test_hic_diverging_scale_follows_the_selected_percentile():
    node = shutil.which("node")
    if not node:
        pytest.skip("node not installed")
    res = subprocess.run(
        [node, "-e", HIC_HARNESS, str(STATIC_DIR / "renderer.js")], capture_output=True, text=True, timeout=30
    )
    assert res.returncode == 0, f"STDOUT:\n{res.stdout}\nSTDERR:\n{res.stderr}"
    assert "HIC_OK" in res.stdout


# ---------------------------------------------------------------------------
# Untrusted loci
# ---------------------------------------------------------------------------

# A JSON-expressible object on which Number() throws.
POISON = """const poison = () => JSON.parse('{"toString":null,"valueOf":null}');\n"""
LOCUS_FNS = '"resolveChromName", "sessionLocusOrNull"'


def test_session_locus_accepts_only_known_chromosomes_and_numbers():
    _run_node(POISON + r"""
  const state = makeState();
  const ctx = load(sessionCtx(state), ["safeNum", "clampRegion", """ + LOCUS_FNS + r"""]);
  assert.deepEqual(plain(ctx.sessionLocusOrNull({ chrom: "chr1", start: "10", end: 200 })),
                   { chrom: "chr1", start: 10, end: 200 });
  assert.equal(ctx.sessionLocusOrNull({ chrom: "1", start: 0, end: 5 }).chrom, "chr1");
  for (const bad of [poison(), {}, [], [5], null, true, "", " ", "1,000", "x", undefined]) {
    assert.equal(ctx.sessionLocusOrNull({ chrom: "chr1", start: bad, end: 200 }), null, `start ${typeof bad}`);
    assert.equal(ctx.sessionLocusOrNull({ chrom: "chr1", start: 0, end: bad }), null, `end ${typeof bad}`);
  }
  for (const chrom of [poison(), {}, null, "chrZ", "toString", "constructor", true]) {
    assert.equal(ctx.sessionLocusOrNull({ chrom, start: 0, end: 200 }), null);
  }
  for (const locus of [null, undefined, 5, "chr1:1-2"]) assert.equal(ctx.sessionLocusOrNull(locus), null);
  assert.deepEqual(plain(ctx.clampRegion("chr1", poison(), {})), { chrom: "chr1", start: 0, end: 50000 });
""")


def test_apply_session_keeps_the_view_on_an_unusable_locus():
    _run_node(POISON + r"""
  const state = makeState({ start: 1000, end: 2000 });
  const ctx = load(sessionCtx(state), [...SESSION_FNS, """ + LOCUS_FNS + r"""]);
  assert.equal(await ctx.applySession({ tracks: [], locus: { chrom: "chr1", start: poison(), end: 9 } }), true);
  assert.deepEqual([state.chrom, state.start, state.end], ["chr1", 1000, 2000]);
  assert.match(state.statusNotice, /unusable session locus/);
  assert.equal(await ctx.applySession({ tracks: [], locus: { chrom: "chr1", start: 3000, end: 4000 } }), true);
  assert.deepEqual([state.start, state.end], [3000, 4000]);
""")


def test_init_falls_back_to_the_default_locus():
    _run_node(r"""
  const saved = '{"tracks":[{"kind":"genes"}],"locus":{"chrom":"chr1",'
    + '"start":{"toString":null,"valueOf":null},"end":{}}}';
  const state = makeState();
  const applied = [];
  const meta = {
    genome: "g", db_path: "/db", chromosomes: [{ chrom: "chr1", size: 100000 }],
    default_locus: { chrom: "chr1", start: 2000, end: 3000 },
  };
  const node = () => ({});
  const ctx = sessionCtx(state, {
    el: { genomeBadge: node(), dbPathLabel: node(), chromSelect: node() },
    R: { formatBp: String },
    applyTheme: () => {}, bindEvents: () => {}, bindDbModalEvents: () => {}, loadBookmarks: () => {},
    escapeHtml: String,
    apiJson: async () => meta,
    parseHashState: async () => ({ locus: null, session: null }),
    localStorage: { getItem: () => saved },
    sessionStorageKey: () => "k",
    applySessionOrStarters: async (s) => applied.push(s),
  });
  load(ctx, ["init", "safeNum", "clampRegion", """ + LOCUS_FNS + r"""]);
  await ctx.init();
  assert.deepEqual(ctx.log.status.filter((m) => /Failed/.test(m)), []);
  assert.deepEqual([state.chrom, state.start, state.end], ["chr1", 2000, 3000]);
  assert.equal(applied.length, 1);
""")


def test_hash_locus_without_digits_is_ignored():
    _run_node(r"""
  const window = { location: { hash: "#chr1:,-," } };
  const ctx = load(sessionCtx(makeState(), { window }),
    ["safeNum", "safeDecodeURIComponent", "parseHashState", """ + LOCUS_FNS + r"""]);
  assert.equal((await ctx.parseHashState()).locus, null);
  window.location.hash = "#chr1:1,000-2,000";
  assert.deepEqual(plain((await ctx.parseHashState()).locus), { chrom: "chr1", start: 1000, end: 2000 });
""")


# ---------------------------------------------------------------------------
# A failed session apply must not leave autosave off
# ---------------------------------------------------------------------------


def test_failed_apply_over_a_view_restores_it_and_autosave():
    # The real applySession fails before and after it has replaced the tracks.
    _run_node(r"""
  for (const when of ["before", "after"]) {
    for (const suppressed of [false, true]) {
      const old = [{ kind: "genes", id: "old" }];
      const state = makeState({
        tracks: old, trackMap: { d: { type: "dense" } }, start: 1000, end: 2000,
        sessionReady: true, suppressAutoSaveUntilEdit: suppressed,
      });
      const writes = [];
      const ctx = sessionCtx(state, {
        localStorage: { setItem: (k, v) => writes.push(v) },
        sessionStorageKey: () => "k",
        serializeSession: () => ({ ids: state.tracks.map((t) => t.id) }),
      });
      let renders = 0;
      ctx.renderTrackList = () => {
        ctx.scheduleAutoSave();
        if (++renders === 1 && when === "after") throw new TypeError("late failure");
      };
      load(ctx, [...SESSION_FNS, "resolveChromName", "sessionLocusOrNull", "scheduleAutoSave",
                 "cancelPendingSaves", "applySessionKeepingView"]);
      const sess = when === "before"
        ? JSON.parse('{"tracks":[{"kind":{"toString":1}}]}')
        : { tracks: [{ kind: "track", track: "d" }], locus: { chrom: "chr1", start: 5000, end: 6000 } };
      assert.equal(await ctx.applySessionKeepingView(sess, { isUserImport: true }, "preset \"p\""), null);
      await sleep(350);
      assert.equal(state.tracks, old, when);
      assert.deepEqual([state.start, state.end], [1000, 2000]);
      assert.equal(state.sessionReady, true);
      assert.equal(state.suppressAutoSaveUntilEdit, suppressed);
      assert.match(ctx.log.status.at(-1), /Could not apply preset "p" .*kept the previous view/);
      assert.deepEqual(writes, suppressed ? [] : ['{"ids":["old"]}'], `${when}/${suppressed}`);
    }
  }
""")


def test_failed_apply_during_a_db_switch_leaves_the_new_view_alone():
    _run_node(r"""
  const state = makeState({ tracks: [{ id: "old" }], dbSwitchGen: 1 });
  const fresh = [{ id: "new-db" }];
  const ctx = sessionCtx(state, {
    applySession: async () => { state.dbSwitchGen += 1; state.tracks = fresh; throw new Error("boom"); },
  });
  load(ctx, ["applySessionKeepingView"]);
  assert.equal(await ctx.applySessionKeepingView({}, {}, "x"), null);
  assert.equal(state.tracks, fresh);
  assert.equal(state.sessionReady, false, "the DB switch owns the ready flag");
  assert.deepEqual(ctx.log.status, []);
  ctx.applySession = async () => false;
  assert.equal(await ctx.applySessionKeepingView({}, {}, "x"), false);
""")


def test_failed_yaml_import_does_not_claim_success():
    _run_node(r"""
  let outcome;
  const state = makeState();
  const ctx = load(sessionCtx(state, {
    apiJson: async () => ({ session: { tracks: [] }, warnings: [] }),
    applySessionKeepingView: async () => outcome,
  }), ["importMishaBrowserYamlText"]);
  for (const [result, last] of [[null, /Importing/], [false, /YAML import failed/], [true, /Imported 0 track/]]) {
    outcome = result;
    await ctx.importMishaBrowserYamlText("x", "f.yaml");
    assert.match(ctx.log.status.at(-1), last);
  }
""")


def test_every_session_apply_goes_through_a_safe_path():
    src = APP_JS.read_text(encoding="utf-8")
    # The only direct calls are inside applySessionKeepingView and applySessionOrStarters.
    assert src.count("await applySession(") == 2
    assert src.count("await applySessionKeepingView(") == 4
