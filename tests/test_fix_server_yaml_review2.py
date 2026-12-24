"""Regression tests for server, security, CLI, and YAML interop review-2 fixes."""

from __future__ import annotations

import asyncio
import json
import threading
from pathlib import Path
from typing import Any

import pytest
import yaml
from fastapi.testclient import TestClient

from misha_browser import cli
from misha_browser import server as server_mod
from misha_browser.engine import HeavyQueryTimeout
from misha_browser.server import MAX_NAME_CHARS, TokenAuthMiddleware, create_app
from misha_browser.yaml_interop import (
    export_misha_browser_yaml,
    import_misha_browser_yaml,
    resolve_yaml_misha_root,
)

TOKEN = "r3view2-Token_456"


def _build_db(db_dir: Path) -> Path:
    (db_dir / "tracks").mkdir(parents=True, exist_ok=True)
    (db_dir / "seq").mkdir(parents=True, exist_ok=True)
    (db_dir / "chrom_sizes.txt").write_text("chr1\t4096\n", encoding="utf-8")
    (db_dir / "seq" / "chr1.seq").write_bytes(b"ACGT" * 1024)
    (db_dir / "genome_info.yaml").write_text("name: rev2_syn\n", encoding="utf-8")
    return db_dir


@pytest.fixture()
def db_dir(tmp_path: Path) -> Path:
    return _build_db(tmp_path / "db")


@pytest.fixture()
def run_cli(db_dir: Path, monkeypatch, capsys):
    """Run cli.main without building an app or binding a port."""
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


class _FakeYamlEngine:
    def __init__(self) -> None:
        self._lock = threading.RLock()
        self._track_names = ["sig.a", "sig.b", "hic.from_info", "hic.from_hdr"]
        self._track_info_cache = {"hic.from_info": {"dimensions": 2}}
        self._track_header_cache = {"hic.from_hdr": {"dimensions": 2}}
        self._interval_names = ["ivs"]
        self.exons_set = "intervs.global.exon"
        self.chrom_sizes = {"chr1": 100_000}
        self.genome_name = "fake"
        self.db_path = "/fake/db"

    def resolve_chrom(self, chrom: str) -> str | None:
        return chrom if chrom in self.chrom_sizes else None

    def clamp_region(self, chrom: str, start: int, end: int) -> tuple[str, int, int]:
        return chrom, max(0, start), min(end, self.chrom_sizes[chrom])

    def parse_locus(self, _query: str) -> None:
        return None

    def search_genes(self, _query: str, limit: int = 20) -> list[dict[str, Any]]:
        return []


# ---------------------------------------------------------------------------
# server.py: CSRF scheme check, TokenAuthMiddleware hardening, caps, errors
# ---------------------------------------------------------------------------


@pytest.mark.parametrize(
    "base_url, origin, expected",
    [
        ("http://localhost:8765", "https://localhost:8765", 403),
        ("https://localhost:8765", "http://localhost:8765", 403),
        ("https://localhost:8765", "https://localhost:8765", 200),
        ("http://localhost:8765", "http://localhost:8765", 200),
    ],
)
def test_csrf_rejects_cross_scheme_on_explicit_ports(
    db_dir: Path, base_url: str, origin: str, expected: int
) -> None:
    with TestClient(create_app(db_dir), base_url=base_url) as client:
        assert client.post("/api/reload", headers={"Origin": origin}).status_code == expected


@pytest.mark.parametrize("bad", ["", "has space", "semi;colon", "ünicode", None])
def test_token_auth_middleware_validates_token_in_init(bad: Any) -> None:
    async def _inner(_scope: Any, _receive: Any, _send: Any) -> None:
        pass

    with pytest.raises(ValueError, match="auth_token"):
        TokenAuthMiddleware(_inner, bad)


@pytest.mark.parametrize("scheme, expect_secure", [("https", True), ("http", False)])
def test_token_auth_cookie_secure_flag_matches_scheme(scheme: str, expect_secure: bool) -> None:
    messages: list[dict[str, Any]] = []

    async def _inner(_scope: Any, _receive: Any, _send: Any) -> None:
        pass

    async def _send(msg: dict[str, Any]) -> None:
        messages.append(msg)

    mw = TokenAuthMiddleware(_inner, TOKEN)
    scope = {
        "type": "http",
        "scheme": scheme,
        "method": "GET",
        "path": "/",
        "query_string": f"token={TOKEN}".encode("utf-8"),
        "headers": [],
    }
    asyncio.run(mw(scope, None, _send))
    start = next(m for m in messages if m["type"] == "http.response.start")
    assert start["status"] == 303
    headers = {k.decode("latin1").lower(): v.decode("latin1") for k, v in start["headers"]}
    cookie = headers["set-cookie"].lower()
    assert "httponly" in cookie and "samesite=strict" in cookie
    assert ("secure" in cookie) is expect_secure


def test_name_length_caps_on_fragment_vplot2d_and_hic_specs(db_dir: Path) -> None:
    long_name = "x" * (MAX_NAME_CHARS + 1)
    base = {"chrom": "chr1", "start": 0, "end": 1024}
    cases = [
        ("/api/fragments/query", {**base, "tracks": [{"id": long_name, "alias": "a"}]}),
        ("/api/fragments/query", {**base, "tracks": [{"id": "t", "alias": long_name}]}),
        ("/api/fragments/query", {**base, "tracks": [{"id": "t", "alias": "a", "feature": long_name}]}),
        ("/api/fragments/query", {**base, "tracks": [{"id": "t", "alias": "a", "render_mode": long_name}]}),
        ("/api/models/vplot2d", {**base, "tracks": [{"id": long_name, "model_alias": "m"}]}),
        ("/api/models/vplot2d", {**base, "tracks": [{"id": "t", "model_alias": long_name}]}),
        ("/api/models/vplot2d", {**base, "tracks": [{"id": "t", "model_alias": "m", "feature": long_name}]}),
        ("/api/models/vplot2d", {**base, "tracks": [{"id": "t", "model_alias": "m", "scale": long_name}]}),
        ("/api/models/vplot2d", {**base, "tracks": [{"id": "t", "model_alias": "m", "edit_id": long_name}]}),
        ("/api/hic", {**base, "tracks": [{"id": long_name}]}),
        ("/api/hic", {**base, "tracks": [{"id": "t", "kind": long_name}]}),
        ("/api/hic", {**base, "tracks": [{"id": "t", "track": long_name}]}),
        ("/api/hic", {**base, "tracks": [{"id": "t", "func": long_name}]}),
        ("/api/hic", {**base, "tracks": [{"id": "t", "norm": long_name}]}),
        ("/api/hic", {**base, "tracks": [{"id": "t", "model_alias": long_name}]}),
        ("/api/hic", {**base, "tracks": [{"id": "t", "head": long_name}]}),
        ("/api/hic", {**base, "tracks": [{"id": "t", "edit_id": long_name}]}),
    ]
    with TestClient(create_app(db_dir)) as client:
        for url, payload in cases:
            res = client.post(url, json=payload)
            assert res.status_code == 422, (url, payload, res.status_code)
            assert "at most" in res.json()["detail"][0]["msg"]


def test_unexpected_errors_return_generic_500_on_hic_vplot2d_and_fragments(
    db_dir: Path, caplog
) -> None:
    secret = "/secret/internal/path"

    def _boom(*_args: Any, **_kwargs: Any) -> Any:
        raise KeyError(secret)

    def _bad_runtime(*_args: Any, **_kwargs: Any) -> Any:
        raise RuntimeError("bad hic query")

    payload = {"chrom": "chr1", "start": 0, "end": 1024, "tracks": []}
    with TestClient(create_app(db_dir)) as client:
        eng = client.app.state.engine
        eng.query_hic = _boom
        eng.query_model_2d = _boom
        eng.query_fragments = _boom
        for url in ("/api/hic", "/api/models/vplot2d", "/api/fragments/query"):
            res = client.post(url, json=payload)
            assert res.status_code == 500, url
            assert secret not in res.text
            assert "server log" in res.json()["detail"]
        assert caplog.text.count(secret) >= 3
        assert all(r.exc_info for r in caplog.records if r.name == server_mod.__name__)

        eng.query_hic = _bad_runtime
        res_rt = client.post("/api/hic", json=payload)
        assert res_rt.status_code == 400
        assert res_rt.json()["detail"] == "bad hic query"


def test_view_token_forwarded_to_genes_and_intervals(db_dir: Path) -> None:
    seen: list[tuple[str, Any]] = []
    with TestClient(create_app(db_dir)) as client:
        eng = client.app.state.engine

        def _fake_genes(chrom: str, start: int, end: int, collapse_isoforms: bool = True, view_token: Any = None):
            seen.append(("genes", view_token))
            return {"chrom": chrom, "start": start, "end": end, "genes": []}

        def _fake_intervals(name: str, chrom: str, start: int, end: int, view_token: Any = None):
            seen.append(("intervals", view_token))
            return {"name": name, "chrom": chrom, "start": start, "end": end, "items": []}

        eng.query_genes = _fake_genes
        eng.query_intervals = _fake_intervals

        r1 = client.get(
            "/api/genes",
            params={"chrom": "chr1", "start": 0, "end": 100},
            headers={"X-View-Client": "client-a", "X-View-Seq": "7"},
        )
        r2 = client.get(
            "/api/intervals",
            params={"name": "ivs", "chrom": "chr1", "start": 0, "end": 100},
            headers={"X-View-Client": "client-a", "X-View-Seq": "8"},
        )
        r_stale = client.get(
            "/api/genes",
            params={"chrom": "chr1", "start": 0, "end": 100},
            headers={"X-View-Client": "client-a", "X-View-Seq": "6"},
        )
        assert r1.status_code == 200
        assert r2.status_code == 200
        assert r_stale.status_code == 409
        assert seen == [("genes", ("client-a", 7)), ("intervals", ("client-a", 8))]


@pytest.mark.parametrize(
    "msg, expected_status",
    [
        ("Heavy query exceeded the 5 s time limit and was stopped.", 504),
        ("The heavy-query worker was still busy after 5 s; try again later.", 503),
    ],
)
def test_heavy_query_timeout_returns_504_or_503(
    db_dir: Path, msg: str, expected_status: int
) -> None:
    def _timeout(*_args: Any, **_kwargs: Any) -> Any:
        raise HeavyQueryTimeout(msg)

    with TestClient(create_app(db_dir)) as client:
        eng = client.app.state.engine
        eng.query_quantile = _timeout
        eng.query_screen = _timeout
        for url in ("/api/quantile", "/api/screen"):
            res = client.post(url, json={"expr": "1"})
            assert res.status_code == expected_status, url
            assert res.json()["detail"] == msg


# ---------------------------------------------------------------------------
# cli.py: --ag-window, --allowed-host, wildcard IPv6, --profile, dup aliases
# ---------------------------------------------------------------------------


@pytest.mark.parametrize("raw, expected", [("2048", 2048), ("4096", 4096), ("131072", 131072)])
def test_cli_ag_window_accepts_valid_multiples(raw: str, expected: int) -> None:
    assert cli.parse_args(["--ag-window", raw]).ag_window == expected


@pytest.mark.parametrize("bad", ["0", "-2048", "1024", "3000", "abc"])
def test_cli_ag_window_rejects_invalid_values(bad: str, capsys) -> None:
    with pytest.raises(SystemExit):
        cli.parse_args([f"--ag-window={bad}"])
    assert "Invalid --ag-window" in capsys.readouterr().err


@pytest.mark.parametrize("bad", ["*.", "*..", "*. "])
def test_cli_allowed_host_rejects_bare_wildcard_dot(bad: str, db_dir: Path, run_cli) -> None:
    with pytest.raises(ValueError):
        cli._validate_allowed_host(bad)
    with pytest.raises(SystemExit) as info:
        run_cli("--db", str(db_dir), "--no-open", "--allowed-host", bad)
    assert info.value.code == 1


def test_cli_allowed_host_adds_both_bare_and_bracketed_ipv6(db_dir: Path, run_cli) -> None:
    seen_bare, _, _ = run_cli("--db", str(db_dir), "--no-open", "--allowed-host", "2001:db8::1")
    assert "2001:db8::1" in seen_bare["allowed_hosts"]
    assert "[2001:db8::1]" in seen_bare["allowed_hosts"]

    seen_br, _, _ = run_cli("--db", str(db_dir), "--no-open", "--allowed-host", "[2001:db8::2]")
    assert "2001:db8::2" in seen_br["allowed_hosts"]
    assert "[2001:db8::2]" in seen_br["allowed_hosts"]

    assert cli._validate_allowed_host("*.example.com") == "*.example.com"
    assert cli._validate_allowed_host("*") == "*"


@pytest.mark.parametrize(
    "host, expected",
    [
        ("0.0.0.0", True),
        ("::", True),
        ("::0", True),
        ("0::0", True),
        ("[0::0]", True),
        ("0000:0000:0000:0000:0000:0000:0000:0000", True),
        ("127.0.0.1", False),
        ("::1", False),
        ("[::1]", False),
        ("192.168.1.5", False),
        ("localhost", False),
        ("mybox.local", False),
    ],
)
def test_cli_is_wildcard_host_handles_ipv6_zero_forms(host: str, expected: bool) -> None:
    assert cli._is_wildcard_host(host) is expected


def test_cli_alt_ipv6_wildcard_bind_treated_as_wildcard(db_dir: Path, run_cli) -> None:
    seen, out, err = run_cli("--db", str(db_dir), "--no-open", "--host", "0::0")
    assert seen["auth_token"]
    assert f"http://127.0.0.1:8765/?token={seen['auth_token']}" in out
    assert "no --allowed-host given" in err


def test_profile_validated_with_env_root_and_clean_cli_error(
    tmp_path: Path, monkeypatch, capsys
) -> None:
    cfg = tmp_path / "cfg.yaml"
    cfg.write_text("profiles:\n  local:\n    misha_root: /tmp/local_db\n", encoding="utf-8")

    monkeypatch.setenv("MISHA_BROWSER_SERVER_ROOT", "/env/db")
    assert resolve_yaml_misha_root(cfg) == "/env/db"
    assert resolve_yaml_misha_root(cfg, profile="local") == "/env/db"
    with pytest.raises(ValueError, match="Profile 'missing' not found"):
        resolve_yaml_misha_root(cfg, profile="missing")

    non_dict = tmp_path / "list.yaml"
    non_dict.write_text("- item1\n", encoding="utf-8")
    with pytest.raises(ValueError, match="Profile 'local' not found"):
        resolve_yaml_misha_root(non_dict, profile="local")

    with pytest.raises(SystemExit) as info:
        cli.main(["--config", str(cfg), "--profile", "missing", "--no-open"])
    assert info.value.code == 1
    err = capsys.readouterr().err
    assert "Profile 'missing' not found" in err and "Traceback" not in err

    bomb_cfg = tmp_path / "bomb.yaml"
    bomb_cfg.write_text("a: &a [1, 2]\nb: [*a, *a]\n", encoding="utf-8")
    with pytest.raises(SystemExit) as info_bomb:
        cli.main(["--config", str(bomb_cfg), "--no-open"])
    assert info_bomb.value.code == 1
    err_bomb = capsys.readouterr().err
    assert "aliases/anchors" in err_bomb and "Traceback" not in err_bomb


def test_cli_rejects_duplicate_model_aliases_across_flags(
    db_dir: Path, tmp_path: Path, run_cli
) -> None:
    loader_py = tmp_path / "dummy_loader.py"
    loader_py.write_text(
        "class _Dummy:\n"
        "    seq_len = 64\n"
        "    bin_size = 1\n"
        "    track_names = ['sig']\n"
        "    def score(self, codes):\n"
        "        return None\n"
        "def make():\n"
        "    return _Dummy()\n",
        encoding="utf-8",
    )

    dup_cases = [
        ("--cuthead", "dup=/a.pt", "--cuthead", "dup=/b.pt"),
        ("--cuthead", "dup=/a.pt", "--cherimoya", "dup=/b.torch"),
        ("--cherimoya", "dup=/a.torch", "--alphagenome", "dup=/b.safetensors"),
        ("--cuthead", "dup=/a.pt", "--model-loader", f"dup={loader_py}:make"),
    ]
    for args in dup_cases:
        with pytest.raises(SystemExit) as info:
            run_cli("--db", str(db_dir), "--no-open", *args)
        assert info.value.code == 1

    # Distinct aliases across all flags succeed.
    seen, _, _ = run_cli(
        "--db",
        str(db_dir),
        "--no-open",
        "--cuthead",
        "m1=/a.pt",
        "--cherimoya",
        "m2=/b.torch",
        "--alphagenome",
        "m3=/c.safetensors",
        "--model-loader",
        f"m4={loader_py}:make",
    )
    assert [s["alias"] for s in seen["initial_model_specs"]] == ["m1", "m2", "m3"]
    assert list(seen["initial_models"]) == ["m4"]


# ---------------------------------------------------------------------------
# yaml_interop.py: alias bomb, groups, colorBy, collapseIsoforms, omissions, 2D
# ---------------------------------------------------------------------------


def test_yaml_rejects_aliases_and_anchors(tmp_path: Path, db_dir: Path) -> None:
    bomb = (
        "a: &a [lol, lol, lol, lol]\n"
        "b: &b [*a, *a, *a, *a]\n"
        "c: &c [*b, *b, *b, *b]\n"
    )
    with pytest.raises(yaml.YAMLError, match="aliases/anchors"):
        import_misha_browser_yaml(bomb, _FakeYamlEngine())
    with pytest.raises(yaml.YAMLError, match="aliases/anchors"):
        import_misha_browser_yaml("x: *undefined\n", _FakeYamlEngine())

    bomb_file = tmp_path / "bomb.yaml"
    bomb_file.write_text(bomb, encoding="utf-8")
    with pytest.raises(yaml.YAMLError, match="aliases/anchors"):
        resolve_yaml_misha_root(bomb_file)

    with TestClient(create_app(db_dir)) as client:
        res = client.post("/api/config/import-yaml", json={"yaml": bomb})
        assert res.status_code == 400
        assert "aliases/anchors" in res.json()["detail"]

    # Plain strings containing '&' and '*' are unaffected.
    ok = import_misha_browser_yaml(
        'panels:\n  - name: p\n    y_title: "A & B * C"\n    tracks: [sig.a]\n',
        _FakeYamlEngine(),
    )
    assert ok["session"]["tracks"][0]["label"] == "A & B * C"


def test_yaml_roundtrips_track_groups_color_by_and_collapse_isoforms() -> None:
    session = {
        "locus": {"chrom": "chr1", "start": 100, "end": 5000},
        "trackGroups": [
            {
                "id": "grp_1",
                "label": "ChIP Panel",
                "color": "#a855f7",
                "collapsed": True,
                "sharedScale": True,
            }
        ],
        "vtracks": [],
        "tracks": [
            {"kind": "genes", "label": "Gene Models", "height": 80, "collapseIsoforms": False, "groupId": "grp_1"},
            {"kind": "interval", "intervalName": "ivs", "label": "CREs", "colorBy": "class", "groupId": "grp_1"},
            {"kind": "interval", "intervalName": "ivs", "label": "Plain", "colorBy": "auto"},
            {
                "kind": "track",
                "track": "sig.a",
                "label": "A",
                "groupId": "grp_1",
                "scaleMode": "group:grp_1",
                "color": "#38bdf8",
            },
            {
                "kind": "expr",
                "expr": "sig.b * 2",
                "label": "B2",
                "groupId": "grp_1",
                "scaleMode": "group:grp_1",
                "color": "#22c55e",
            },
            {
                "kind": "heatmap",
                "label": "HM",
                "tracks": ["sig.a", "sig.b"],
                "groupId": "grp_1",
            },
            {
                "kind": "track",
                "track": "sig.b",
                "label": "Dangling",
                "groupId": "grp_missing",
            },
        ],
    }

    dumped = export_misha_browser_yaml(session, db_path="/fake/db", genome="fake")
    raw = yaml.safe_load(dumped)
    assert raw["x_mishadb_track_groups"] == session["trackGroups"]
    panels = raw["panels"]
    assert panels[0]["x_mishadb_collapse_isoforms"] is False
    assert panels[0]["x_mishadb_group_id"] == "grp_1"
    assert panels[1]["x_mishadb_color_by"] == "class"
    assert panels[1]["x_mishadb_group_id"] == "grp_1"
    assert "x_mishadb_color_by" not in panels[2]
    assert panels[3]["x_mishadb_group_id"] == "grp_1"
    assert panels[3]["x_mishadb_scale_group"] == "group:grp_1"
    assert panels[4]["x_mishadb_group_id"] == "grp_1"
    assert panels[4]["x_mishadb_scale_group"] == "group:grp_1"
    assert panels[5]["x_mishadb_group_id"] == "grp_1"
    assert "x_mishadb_group_id" not in panels[6]

    reimp = import_misha_browser_yaml(dumped, _FakeYamlEngine())
    json.dumps(reimp, allow_nan=False)
    rsess = reimp["session"]
    assert rsess["trackGroups"] == session["trackGroups"]
    rtracks = rsess["tracks"]
    assert rtracks[0]["collapseIsoforms"] is False
    assert rtracks[0]["groupId"] == "grp_1"
    assert rtracks[1]["colorBy"] == "class"
    assert rtracks[1]["groupId"] == "grp_1"
    assert "colorBy" not in rtracks[2]
    assert rtracks[3]["groupId"] == "grp_1" and rtracks[3]["scaleMode"] == "group:grp_1"
    assert rtracks[4]["groupId"] == "grp_1" and rtracks[4]["scaleMode"] == "group:grp_1"
    assert rtracks[5]["groupId"] == "grp_1"
    assert "groupId" not in rtracks[6]


def test_yaml_import_validates_untrusted_extension_fields() -> None:
    res_scalar = import_misha_browser_yaml("x_mishadb_track_groups: 5\n", _FakeYamlEngine())
    assert res_scalar["session"]["trackGroups"] == []
    assert any("x_mishadb_track_groups" in w for w in res_scalar["warnings"])

    res = import_misha_browser_yaml(
        """
x_mishadb_track_groups:
  - 42
  - {id: true, label: badbool}
  - {id: g1, label: Good, color: mystery, collapsed: "false", sharedScale: true}
panels:
  - {name: g, type: annotation, x_mishadb_collapse_isoforms: "false", x_mishadb_group_id: nope}
  - {name: iv, type: intervals, intervals: ivs, x_mishadb_color_by: 123, x_mishadb_group_id: g1}
""",
        _FakeYamlEngine(),
    )
    json.dumps(res, allow_nan=False)
    groups = res["session"]["trackGroups"]
    assert groups == [{"id": "g1", "label": "Good", "color": "#94a3b8", "collapsed": False, "sharedScale": True}]
    genes_t, iv_t = res["session"]["tracks"]
    assert genes_t["collapseIsoforms"] is True
    assert "groupId" not in genes_t
    assert "colorBy" not in iv_t
    assert iv_t["groupId"] == "g1"
    joined = "\n".join(res["warnings"])
    for needle in ("not a mapping", "valid 'id'", "mystery", "x_mishadb_collapse_isoforms", "unknown x_mishadb_group_id", "x_mishadb_color_by"):
        assert needle in joined, needle


def test_yaml_export_notes_omitted_hic_and_motif_tracks() -> None:
    yaml_out = export_misha_browser_yaml(
        {
            "locus": {"chrom": "chr1", "start": 0, "end": 1000},
            "vtracks": [],
            "tracks": [
                {"kind": "track", "track": "sig.a", "label": "A"},
                {"kind": "model", "modelAlias": "m", "head": "h"},
                {"kind": "fragments", "fragAlias": "f"},
                {"kind": "hic", "track": "hic.from_info"},
                {"kind": "model_hic", "modelAlias": "m", "head": "contact_maps:0"},
                {"kind": "pwm", "pssmId": "CTCF"},
                {"kind": "pwm", "pssmId": "REST"},
                {"kind": "pssm_hits", "pssmId": "CTCF"},
            ],
        },
        db_path="/fake/db",
        genome="fake",
    )
    assert "1 live ML model virtual track(s) were omitted" in yaml_out
    assert "1 2D pyvplot fragment track(s) were omitted" in yaml_out
    assert "2 2D Hi-C / contact-map track(s) (hic / model_hic) were omitted" in yaml_out
    assert "3 motif / PSSM track(s) (pwm / pssm_hits) were omitted" in yaml_out
    panels = yaml.safe_load(yaml_out)["panels"]
    assert len(panels) == 1 and panels[0]["tracks"] == ["sig.a"]


def test_yaml_import_warns_and_skips_2d_tracks_in_data_panels() -> None:
    res = import_misha_browser_yaml(
        """
panels:
  - name: only_2d_info
    type: data
    tracks: [hic.from_info]
  - name: mixed_hdr
    type: data
    tracks: [sig.a, hic.from_hdr]
  - name: inline_2d
    type: data
    tracks:
      - {name: ih, src: hic.from_info}
  - name: hm_2d
    type: data
    x_mishadb_kind: heatmap
    x_mishadb_source_tracks: [sig.b, hic.from_hdr]
    tracks: [sig.b, hic.from_hdr]
""",
        _FakeYamlEngine(),
    )
    tracks = res["session"]["tracks"]
    assert [(t["kind"], t.get("track") or t.get("tracks")) for t in tracks] == [
        ("track", "sig.a"),
        ("heatmap", ["sig.b"]),
    ]
    two_d_warnings = [w for w in res["warnings"] if "2D track" in w]
    assert len(two_d_warnings) == 4
