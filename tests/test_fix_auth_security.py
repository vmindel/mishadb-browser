"""Regression tests: access token, CSRF default ports, input size caps, generic 500s, CLI startup."""

from __future__ import annotations

import asyncio
from pathlib import Path

import pytest
from fastapi.testclient import TestClient

from misha_browser import __version__, cli
from misha_browser import server as server_mod
from misha_browser.server import (
    MAX_EXPR_CHARS,
    MAX_NAME_CHARS,
    MAX_PSSM_CHARS,
    MAX_YAML_CHARS,
    ModelStartupError,
    TokenAuthMiddleware,
    auth_cookie_name,
    create_app,
)

TOKEN = "s3cret-Token_123"


def _build_db(db_dir: Path) -> Path:
    (db_dir / "tracks").mkdir(parents=True, exist_ok=True)
    (db_dir / "seq").mkdir(parents=True, exist_ok=True)
    (db_dir / "chrom_sizes.txt").write_text("chr1\t4096\n", encoding="utf-8")
    (db_dir / "seq" / "chr1.seq").write_bytes(b"ACGT" * 1024)
    (db_dir / "genome_info.yaml").write_text("name: auth_syn\n", encoding="utf-8")
    return db_dir


@pytest.fixture()
def db_dir(tmp_path: Path) -> Path:
    return _build_db(tmp_path / "db")


# ---------------------------------------------------------------------------
# Token authentication
# ---------------------------------------------------------------------------


def test_no_token_configured_keeps_open_access(db_dir: Path):
    with TestClient(create_app(db_dir)) as client:
        assert client.get("/api/db").status_code == 200
        assert client.get("/").status_code == 200
        assert client.app.version == __version__


def test_unauthenticated_requests_are_rejected(db_dir: Path):
    with TestClient(create_app(db_dir, auth_token=TOKEN)) as client:
        for method, url in (("get", "/api/db"), ("get", "/api/meta"), ("post", "/api/reload")):
            res = getattr(client, method)(url)
            assert res.status_code == 401, url
            assert "token" in res.json()["detail"]
            assert TOKEN not in res.text
        for url in ("/", "/static/app.js", "/openapi.json", "/docs", "/nope"):
            res = client.get(url)
            assert res.status_code == 401, url
            assert res.headers["content-type"].startswith("text/html")
            assert 'name="token"' in res.text and 'action="/"' in res.text
            assert TOKEN not in res.text

        # Wrong credentials of every kind, including non-ASCII (401, never a 500).
        assert client.get("/api/db?token=wrong").status_code == 401
        assert client.get("/api/db?token=%E2%98%83").status_code == 401
        assert client.get("/api/db", headers={"Authorization": "Bearer wrong"}).status_code == 401
        assert client.get("/api/db", headers={"Authorization": f"Basic {TOKEN}"}).status_code == 401
        client.cookies.set(auth_cookie_name(TOKEN), "wrong")
        assert client.get("/api/db").status_code == 401


def test_bearer_cookie_and_query_are_accepted(db_dir: Path):
    with TestClient(create_app(db_dir, auth_token=TOKEN)) as client:
        assert client.get("/api/db", headers={"Authorization": f"Bearer {TOKEN}"}).status_code == 200
        # Non-GET with ?token= is served directly (no redirect).
        assert client.post(f"/api/reload?token={TOKEN}", follow_redirects=False).status_code == 200
        assert client.get("/api/db").status_code == 401  # no cookie was set by the above

        client.cookies.set(auth_cookie_name(TOKEN), TOKEN)
        assert client.get("/api/db").status_code == 200
        assert client.get("/static/app.js").status_code == 200
        assert client.get("/").status_code == 200


def test_get_with_token_sets_cookie_and_strips_it_from_url(db_dir: Path):
    with TestClient(create_app(db_dir, auth_token=TOKEN)) as client:
        res = client.get(f"/?a=1&token={TOKEN}&b=x%20y", follow_redirects=False)
        assert res.status_code == 303
        assert res.headers["location"] == "/?a=1&b=x%20y"
        cookie = res.headers["set-cookie"].lower()
        assert cookie.startswith(f"{auth_cookie_name(TOKEN)}=".lower())
        for attr in ("httponly", "samesite=strict", "path=/"):
            assert attr in cookie
        # The cookie alone now authenticates.
        assert client.get("/api/db").status_code == 200

        res = client.get(f"/?token={TOKEN}", follow_redirects=False)
        assert res.headers["location"] == "/"


def test_redirect_is_never_protocol_relative(db_dir: Path):
    app = create_app(db_dir, auth_token=TOKEN)
    with TestClient(app) as client:
        res = client.get(f"http://testserver//evil.example/x?token={TOKEN}", follow_redirects=False)
        assert res.status_code == 303
        assert res.headers["location"] == "/evil.example/x"


def test_token_is_removed_from_scope_seen_downstream_and_by_access_log():
    seen: list[bytes] = []

    async def _inner(scope, receive, send):
        seen.append(scope["query_string"])

    async def _send(_message):
        pass

    mw = TokenAuthMiddleware(_inner, TOKEN)
    scope = {
        "type": "http",
        "method": "POST",
        "path": "/api/reload",
        "query_string": f"x=1&token={TOKEN}".encode(),
        "headers": [],
    }
    asyncio.run(mw(scope, None, _send))
    assert seen == [b"x=1"]
    assert scope["query_string"] == b"x=1"


def test_host_check_still_applies_with_valid_token(db_dir: Path):
    with TestClient(create_app(db_dir, auth_token=TOKEN)) as client:
        res = client.get(
            "/api/db", headers={"Host": "evil.example", "Authorization": f"Bearer {TOKEN}"}
        )
        assert res.status_code == 400
        # A spoofed localhost Host header is not enough on its own.
        assert client.get("/api/db", headers={"Host": "localhost"}).status_code == 401


@pytest.mark.parametrize("bad", ["", "has space", "semi;colon", "ünicode"])
def test_create_app_rejects_unusable_tokens(db_dir: Path, bad: str):
    with pytest.raises(ValueError, match="auth_token"):
        create_app(db_dir, auth_token=bad)


# ---------------------------------------------------------------------------
# CSRF default ports
# ---------------------------------------------------------------------------


@pytest.mark.parametrize(
    "base_url, origin, expected",
    [
        ("http://localhost:8765", "http://localhost", 403),
        ("http://localhost:8765", "http://localhost:8765", 200),
        ("http://localhost", "http://localhost:8765", 403),
        ("http://localhost", "http://localhost", 200),
        ("http://localhost", "http://localhost:80", 200),
        ("http://localhost:80", "http://localhost", 200),
        ("http://localhost", "https://localhost", 403),
        ("https://localhost", "https://localhost:443", 200),
    ],
)
def test_csrf_compares_default_ports(db_dir: Path, base_url: str, origin: str, expected: int):
    with TestClient(create_app(db_dir), base_url=base_url) as client:
        assert client.post("/api/reload", headers={"Origin": origin}).status_code == expected


# ---------------------------------------------------------------------------
# Input size caps
# ---------------------------------------------------------------------------


def test_oversized_free_text_fields_are_rejected(db_dir: Path):
    long_expr = "1" * (MAX_EXPR_CHARS + 1)
    long_name = "n" * (MAX_NAME_CHARS + 1)
    signals = {"chrom": "chr1", "start": 0, "end": 1024}
    cases = [
        ("/api/signals", {**signals, "tracks": [{"id": "a", "kind": "expr", "expr": long_expr}]}),
        ("/api/signals", {**signals, "tracks": [{"id": "a", "kind": "heatmap", "tracks": [long_expr]}]}),
        ("/api/quantile", {"expr": long_expr}),
        ("/api/screen", {"expr": long_expr}),
        ("/api/screen", {"expr": "1", "rank_track": long_expr}),
        ("/api/pssms", {"content": "A" * (MAX_PSSM_CHARS + 1)}),
        ("/api/pssms", {"content": "ACGT", "name": long_name}),
        ("/api/config/import-yaml", {"yaml": "#" * (MAX_YAML_CHARS + 1)}),
        ("/api/vtracks", {"name": long_name, "src": "x"}),
        ("/api/edits", {"name": long_name, "ops": []}),
    ]
    with TestClient(create_app(db_dir)) as client:
        for url, payload in cases:
            res = client.post(url, json=payload)
            assert res.status_code == 422, (url, res.status_code)
            assert "at most" in res.json()["detail"][0]["msg"]
        assert client.get("/api/search", params={"q": long_name}).status_code == 422
        # Ordinary values are unaffected.
        assert client.post("/api/pssms", json={"content": "ACGTACGT", "name": "ok"}).status_code == 200


# ---------------------------------------------------------------------------
# Unexpected errors do not leak internals
# ---------------------------------------------------------------------------


def test_unexpected_errors_return_generic_500(db_dir: Path, caplog):
    secret = "/secret/internal/path"

    def _boom(*_args, **_kwargs):
        raise KeyError(secret)

    with TestClient(create_app(db_dir)) as client:
        eng = client.app.state.engine
        eng.query_signals = _boom
        eng.query_pssm_hits = _boom
        eng.register_model_vtrack = _boom
        responses = [
            client.post(
                "/api/signals", json={"chrom": "chr1", "start": 0, "end": 1024, "tracks": []}
            ),
            client.get("/api/pssm/hits", params={"pssm_id": "x", "chrom": "chr1", "start": 0, "end": 100}),
            client.post("/api/models/m/vtracks", json={"head": "h"}),
        ]
        for res in responses:
            assert res.status_code == 500
            assert secret not in res.text
            assert "server log" in res.json()["detail"]
        # The full error is still available server-side.
        assert caplog.text.count(secret) >= 3
        assert all(r.exc_info for r in caplog.records if r.name == server_mod.__name__)


def test_expected_value_errors_stay_informative(db_dir: Path):
    def _bad(*_args, **_kwargs):
        raise ValueError("chrom chrZ does not exist")

    with TestClient(create_app(db_dir)) as client:
        client.app.state.engine.query_signals = _bad
        res = client.post("/api/signals", json={"chrom": "chrZ", "start": 0, "end": 10, "tracks": []})
        assert res.status_code == 400
        assert res.json()["detail"] == "chrom chrZ does not exist"


# ---------------------------------------------------------------------------
# CLI
# ---------------------------------------------------------------------------


@pytest.fixture()
def run_cli(db_dir: Path, monkeypatch, capsys):
    """Run cli.main without building an app or binding a port."""
    monkeypatch.delenv("MISHA_BROWSER_TOKEN", raising=False)
    seen: dict = {}

    def _fake_create_app(**kwargs):
        seen.update(kwargs)
        return object()

    monkeypatch.setattr(cli, "create_app", _fake_create_app)
    monkeypatch.setattr(cli.uvicorn, "run", lambda *_a, **_k: None)

    def _run(*extra: str):
        seen.clear()
        capsys.readouterr()
        cli.main(["--db", str(db_dir), "--no-open", *extra])
        out = capsys.readouterr()
        return seen["auth_token"], out.out, out.err

    return _run


def test_cli_token_defaults(run_cli, monkeypatch):
    token, out, _ = run_cli()
    assert token is None and "token=" not in out

    token, out, err = run_cli("--host", "0.0.0.0")
    assert token and len(token) >= 32
    assert f"http://127.0.0.1:8765/?token={token}" in out
    assert "Access requires the token" in err
    assert run_cli("--host", "0.0.0.0")[0] != token

    token, out, err = run_cli("--host", "0.0.0.0", "--no-token")
    assert token is None and "token=" not in out
    assert "NO authentication" in err

    assert run_cli("--token", "abc123")[0] == "abc123"
    monkeypatch.setenv("MISHA_BROWSER_TOKEN", "from-env")
    assert run_cli()[0] == "from-env"
    assert run_cli("--token", "flag-wins")[0] == "flag-wins"
    assert run_cli("--no-token")[0] is None
    monkeypatch.setenv("MISHA_BROWSER_TOKEN", "")
    assert run_cli()[0] is None


@pytest.mark.parametrize("extra", [["--token", ""], ["--token", "a b"], ["--token", "x", "--no-token"]])
def test_cli_rejects_bad_token_arguments(run_cli, extra):
    with pytest.raises(SystemExit) as info:
        run_cli(*extra)
    assert info.value.code != 0


def test_cli_opens_tokenised_url_only_with_a_display(run_cli, db_dir: Path, monkeypatch):
    opened: list[str] = []

    class _Thread:
        def __init__(self, target, daemon=None):
            self.start = target

    monkeypatch.setattr(cli.threading, "Thread", _Thread)
    monkeypatch.setattr(cli.time, "sleep", lambda _s: None)
    monkeypatch.setattr(cli.webbrowser, "open", opened.append)
    monkeypatch.setattr(cli.sys, "platform", "linux")
    for var in ("DISPLAY", "WAYLAND_DISPLAY", "BROWSER"):
        monkeypatch.delenv(var, raising=False)

    argv = ["--db", str(db_dir), "--token", "abc"]
    cli.main(argv)
    assert opened == []
    monkeypatch.setenv("DISPLAY", ":0")
    cli.main(argv)
    assert opened == ["http://127.0.0.1:8765/?token=abc"]

    monkeypatch.delenv("DISPLAY")
    for platform in ("darwin", "win32"):
        monkeypatch.setattr(cli.sys, "platform", platform)
        assert cli._has_display()


def test_cli_model_loader_failure_is_concise(db_dir: Path, tmp_path: Path, capsys):
    spec = f"mine={tmp_path / 'missing.py'}:factory"
    with pytest.raises(SystemExit) as info:
        cli.main(["--db", str(db_dir), "--no-open", "--model-loader", spec])
    assert info.value.code == 1
    err = capsys.readouterr().err
    assert "mine=" in err and "FileNotFoundError" in err and "Traceback" not in err
    with pytest.raises(FileNotFoundError):
        cli.main(["--db", str(db_dir), "--no-open", "--debug", "--model-loader", spec])


def test_startup_model_failure_names_the_model(db_dir: Path, tmp_path: Path, capsys):
    missing = tmp_path / "nope.torch"
    with pytest.raises(ModelStartupError, match="broken"):
        create_app(db_dir, initial_model_specs=[{"adapter": "cherimoya", "path": str(missing), "alias": "broken"}])
    with pytest.raises(ModelStartupError, match="obj_alias"):
        create_app(db_dir, initial_models={"obj_alias": object()})

    with pytest.raises(SystemExit) as info:
        cli.main(["--db", str(db_dir), "--no-open", "--cherimoya", f"broken={missing}"])
    assert info.value.code == 1
    err = capsys.readouterr().err
    assert "Failed to load model 'broken'" in err and "Traceback" not in err
