"""FastAPI web server for misha-browser."""

from __future__ import annotations

import hashlib
import hmac
import inspect
import logging
import re
import threading
from contextlib import asynccontextmanager
from pathlib import Path
from typing import Annotated, Any
from urllib.parse import quote, unquote_plus, urlsplit

import yaml
from fastapi import FastAPI, Header, HTTPException, Query
from fastapi.responses import HTMLResponse, JSONResponse, Response
from fastapi.staticfiles import StaticFiles
from pydantic import BaseModel, Field, field_validator
from starlette.middleware.gzip import GZipMiddleware
from starlette.middleware.trustedhost import TrustedHostMiddleware
from starlette.requests import HTTPConnection

from . import __version__
from .engine import DEFAULT_HEAVY_QUERY_TIMEOUT, HeavyQueryTimeout, MishaEngine, StaleRequestError
from .yaml_interop import export_misha_browser_yaml, import_misha_browser_yaml


STATIC_DIR = Path(__file__).parent / "static"
logger = logging.getLogger(__name__)

# Host names accepted by default. Rejecting any other Host header blocks DNS-rebinding
# attacks, where a malicious web page points its own domain at 127.0.0.1 to reach this
# server. "testserver" is the Host used by FastAPI's TestClient (CLI production launches
# pass CLI_DEFAULT_ALLOWED_HOSTS without "testserver").
DEFAULT_ALLOWED_HOSTS = ["localhost", "127.0.0.1", "::1", "[::1]", "testserver"]
_UNSAFE_HTTP_METHODS = frozenset({"POST", "PUT", "PATCH", "DELETE"})
_ALLOWED_PSSM_FMTS = frozenset({"iupac", "auto", "jaspar", "meme", "homer", "matrix"})
_DEFAULT_SCHEME_PORTS = {"http": 80, "https": 443}
# URL- and cookie-safe characters only, so a token never needs escaping anywhere.
_AUTH_TOKEN_RE = re.compile(r"[A-Za-z0-9._~-]+")

# Size caps (characters) on free-text request fields; far above anything the UI produces.
MAX_NAME_CHARS = 1_000
MAX_EXPR_CHARS = 20_000
MAX_PSSM_CHARS = 2_000_000
MAX_YAML_CHARS = 2_000_000
MAX_MOTIF_COLLECTION_CHARS = 10_000_000
NameStr = Annotated[str, Field(max_length=MAX_NAME_CHARS)]
ExprStr = Annotated[str, Field(max_length=MAX_EXPR_CHARS)]


def _parse_host_header(raw: str) -> tuple[str | None, int | None]:
    s = raw.strip()
    if not s or any(ch in s for ch in ("/", "?", "#", "@", "\\")) or any(ch.isspace() for ch in s):
        return (None, None)
    try:
        parsed = urlsplit(f"http://{s}")
        port = parsed.port
    except ValueError:
        return (None, None)
    host = parsed.hostname.lower() if parsed.hostname else None
    return (host, port)


class SameOriginCSRFMiddleware:
    """Reject cross-site state-changing browser requests using Origin and Sec-Fetch-Site."""

    def __init__(self, app: Any) -> None:
        self.app = app

    async def __call__(self, scope: dict[str, Any], receive: Any, send: Any) -> None:
        if scope.get("type") == "http" and scope.get("method", "").upper() in _UNSAFE_HTTP_METHODS:
            raw_headers = scope.get("headers") or ()
            sec_fetch_sites: list[str] = []
            origins: list[str] = []
            hosts: list[str] = []
            for k, v in raw_headers:
                kl = k.decode("latin1").lower()
                if kl == "sec-fetch-site":
                    sec_fetch_sites.append(v.decode("latin1"))
                elif kl == "origin":
                    origins.append(v.decode("latin1"))
                elif kl == "host":
                    hosts.append(v.decode("latin1"))

            if any(
                part.strip().lower() == "cross-site"
                for hdr in sec_fetch_sites
                for part in hdr.split(",")
            ):
                resp = JSONResponse(
                    status_code=403,
                    content={"detail": "Cross-site state-changing request blocked."},
                )
                await resp(scope, receive, send)
                return

            if origins:
                if len(origins) != 1 or len(hosts) != 1:
                    resp = JSONResponse(
                        status_code=403,
                        content={"detail": "Cross-site state-changing request blocked."},
                    )
                    await resp(scope, receive, send)
                    return
                origin_raw = origins[0].strip()
                if not origin_raw or origin_raw.lower() == "null":
                    resp = JSONResponse(
                        status_code=403,
                        content={"detail": "Cross-site state-changing request blocked."},
                    )
                    await resp(scope, receive, send)
                    return
                try:
                    parsed_origin = urlsplit(origin_raw)
                    origin_port = parsed_origin.port
                except ValueError:
                    resp = JSONResponse(
                        status_code=403,
                        content={"detail": "Cross-site state-changing request blocked."},
                    )
                    await resp(scope, receive, send)
                    return
                if (
                    parsed_origin.scheme.lower() not in ("http", "https")
                    or not parsed_origin.hostname
                    or parsed_origin.username is not None
                    or parsed_origin.password is not None
                    or parsed_origin.path not in ("", "/")
                    or parsed_origin.query
                    or parsed_origin.fragment
                ):
                    resp = JSONResponse(
                        status_code=403,
                        content={"detail": "Cross-site state-changing request blocked."},
                    )
                    await resp(scope, receive, send)
                    return
                origin_scheme = parsed_origin.scheme.lower()
                req_scheme = str(scope.get("scheme", "http")).lower()
                origin_host = parsed_origin.hostname.lower()
                req_host, req_port = _parse_host_header(hosts[0])
                if req_host is None or origin_host != req_host or origin_scheme != req_scheme:
                    resp = JSONResponse(
                        status_code=403,
                        content={"detail": "Cross-site state-changing request blocked."},
                    )
                    await resp(scope, receive, send)
                    return
                if origin_port is None:
                    origin_port = _DEFAULT_SCHEME_PORTS[origin_scheme]
                if req_port is None:
                    req_port = _DEFAULT_SCHEME_PORTS.get(req_scheme, 80)
                if origin_port != req_port:
                    resp = JSONResponse(
                        status_code=403,
                        content={"detail": "Cross-site state-changing request blocked."},
                    )
                    await resp(scope, receive, send)
                    return

        await self.app(scope, receive, send)


def is_valid_auth_token(token: str) -> bool:
    return _AUTH_TOKEN_RE.fullmatch(token) is not None


def auth_cookie_name(token: str) -> str:
    # Cookies are not port-scoped: naming them after the token keeps instances tunnelled
    # to different localhost ports from overwriting each other.
    return f"mb_auth_{hashlib.sha256(token.encode('utf-8')).hexdigest()[:10]}"


def _strip_token_param(query: bytes) -> bytes:
    return b"&".join(
        part
        for part in query.split(b"&")
        if unquote_plus(part.split(b"=", 1)[0].decode("latin-1")) != "token"
    )


_UNAUTHENTICATED_DETAIL = (
    "Not authenticated. Open the tokenised URL (?token=...) printed by misha-browser at launch, "
    "or send 'Authorization: Bearer <token>'."
)
# The script carries the URL fragment (shared view state) through the sign-in form.
_UNAUTHENTICATED_HTML = """<!doctype html>
<html lang="en">
<head>
<meta charset="utf-8">
<meta name="viewport" content="width=device-width, initial-scale=1">
<title>misha-browser: token required</title>
<style>
body { font-family: system-ui, sans-serif; max-width: 34rem; margin: 4rem auto; padding: 0 1rem; line-height: 1.5; }
input, button { font: inherit; padding: 0.3rem 0.6rem; }
input { width: 22rem; max-width: 100%; }
</style>
</head>
<body>
<h1>Token required</h1>
<p>Open the tokenised URL (<code>http://&hellip;/?token=&hellip;</code>) that <code>misha-browser</code>
printed at launch, or paste the token below.</p>
<form method="get" action="/">
<input type="password" name="token" aria-label="Access token" autocomplete="off" required autofocus>
<button type="submit">Open</button>
</form>
<script>document.forms[0].action = "/" + window.location.hash;</script>
</body>
</html>
"""


class TokenAuthMiddleware:
    """Require a secret token (cookie, Bearer header or ``?token=``) on every HTTP request."""

    def __init__(self, app: Any, token: str) -> None:
        if not isinstance(token, str) or not is_valid_auth_token(token):
            raise ValueError("auth_token must be non-empty and use only A-Z a-z 0-9 . _ ~ -")
        self.app = app
        self._token = token.encode("utf-8")
        self.cookie_name = auth_cookie_name(token)

    def _matches(self, candidate: str) -> bool:
        # Compare bytes: compare_digest raises TypeError on non-ASCII str.
        return hmac.compare_digest(candidate.encode("utf-8", "replace"), self._token)

    async def __call__(self, scope: dict[str, Any], receive: Any, send: Any) -> None:
        if scope.get("type") == "lifespan":
            await self.app(scope, receive, send)
            return
        if scope.get("type") != "http":
            await send({"type": "websocket.close", "code": 1008})
            return

        conn = HTTPConnection(scope)
        query_tokens = conn.query_params.getlist("token")
        query_ok = any(self._matches(t) for t in query_tokens)
        if query_tokens:
            # Nothing downstream needs the secret; this also keeps it out of the access log.
            scope["query_string"] = _strip_token_param(scope.get("query_string", b""))

        if query_ok and scope.get("method") == "GET":
            # Move the token from the address bar into a cookie. Exactly one leading slash,
            # so the Location can never be read as protocol-relative (//other-host).
            location = "/" + quote(scope["path"].lstrip("/"))
            if scope["query_string"]:
                location += "?" + scope["query_string"].decode("latin-1")
            redirect = Response(
                status_code=303,
                headers={"Location": location, "Cache-Control": "no-store"},
            )
            redirect.set_cookie(
                self.cookie_name,
                self._token.decode("utf-8"),
                path="/",
                httponly=True,
                samesite="strict",
                secure=(str(scope.get("scheme", "")).lower() == "https"),
            )
            await redirect(scope, receive, send)
            return

        scheme, _, bearer = conn.headers.get("authorization", "").partition(" ")
        if (
            query_ok
            or self._matches(conn.cookies.get(self.cookie_name, ""))
            or (scheme.lower() == "bearer" and self._matches(bearer.strip()))
        ):
            await self.app(scope, receive, send)
            return

        headers = {"Cache-Control": "no-store", "WWW-Authenticate": "Bearer"}
        path = scope.get("path", "")
        denied: Response
        if path == "/api" or path.startswith("/api/"):
            denied = JSONResponse(
                status_code=401, content={"detail": _UNAUTHENTICATED_DETAIL}, headers=headers
            )
        else:
            denied = HTMLResponse(status_code=401, content=_UNAUTHENTICATED_HTML, headers=headers)
        await denied(scope, receive, send)


class ModelStartupError(RuntimeError):
    """A model requested at launch failed to load."""


class SignalTrackRequest(BaseModel):
    id: str
    kind: str = "track"  # "track" | "expr" | "pwm" | "heatmap" | "model"
    track: ExprStr | None = None
    tracks: list[ExprStr] | None = None
    expr: ExprStr | None = None
    pssm_id: NameStr | None = None
    model_alias: NameStr | None = None
    head: NameStr | None = None
    edit_id: NameStr | None = None
    vtrack_name: NameStr | None = None
    stride: int | None = Field(default=None, ge=1)
    strand_mode: str = "bidirect"  # "bidirect" | "fwd" | "rev"
    prior: float | None = Field(default=None, gt=0.0, lt=0.5, allow_inf_nan=False)
    rel_thresh: float | None = Field(default=None, ge=0.0, le=1.0, allow_inf_nan=False)
    binsize: str | int = "auto"  # "auto" | "native" | int >= 1
    func: str | None = None  # "avg" | "max" | "min" | "sum" | "stdev" | "lse" | "pwm.max" | "pwm" | "pwm.count"
    nan_as_zero: bool = False
    sshift: int = 0
    eshift: int = 0


class SignalsQueryRequest(BaseModel):
    chrom: str
    start: int
    end: int
    width_px: int = Field(default=1400, ge=200, le=6000)
    tracks: list[SignalTrackRequest] = Field(default_factory=list, max_length=256)


class VTrackCreateRequest(BaseModel):
    name: NameStr
    src: ExprStr | None = None
    func: str = "avg"
    sshift: int = 0
    eshift: int = 0
    params: Any = None
    kmer: ExprStr | None = None
    strand: int | None = None


class QuantileRequest(BaseModel):
    expr: str = Field(..., min_length=1, max_length=MAX_EXPR_CHARS)
    percentile: float = Field(default=0.99, ge=0.0, le=1.0, allow_inf_nan=False)
    chrom: str | None = None
    nan_as_zero: bool = False
    iterator: int | None = Field(default=None, ge=1, le=1_000_000)


class PssmCreateRequest(BaseModel):
    fmt: str = "iupac"  # "iupac" | "auto" | "jaspar" | "meme" | "homer" | "matrix"
    content: str = Field(..., max_length=MAX_PSSM_CHARS)
    name: NameStr | None = None
    prior: float = Field(default=0.01, gt=0.0, lt=0.5, allow_inf_nan=False)

    @field_validator("fmt")
    @classmethod
    def _validate_fmt(cls, value: str) -> str:
        fmt_l = str(value).strip().lower()
        if fmt_l not in _ALLOWED_PSSM_FMTS:
            raise ValueError(
                f"Unsupported motif format '{value}'; expected one of {', '.join(sorted(_ALLOWED_PSSM_FMTS))}."
            )
        return fmt_l


class ScreenRequest(BaseModel):
    expr: str = Field(..., min_length=1, max_length=MAX_EXPR_CHARS)
    chrom: str | None = None
    iterator: int = Field(default=20, ge=1, le=1_000_000)
    max_regions: int = Field(default=500, ge=1, le=2_000)
    rank_track: ExprStr | None = None


class YamlExportRequest(BaseModel):
    session: dict[str, Any]


class YamlImportRequest(BaseModel):
    yaml: str = Field(..., max_length=MAX_YAML_CHARS)


class ModelDiscoverRequest(BaseModel):
    path: str


class ModelLoadRequest(BaseModel):
    adapter: str = "cuthead"  # "cuthead" | "cuthead_runs" | "cherimoya" | "alphagenome"
    path: str
    alias: NameStr | None = None
    cond: int | str = 0
    bias_center: str | float | None = None
    track_idx: int = Field(default=0, ge=0)
    group_idx: int | None = Field(default=None, ge=0)
    in_window: int | None = Field(default=None, ge=1)
    out_window: int | None = Field(default=None, ge=1)
    out_span: int | None = Field(default=None, ge=128)
    organism: str | None = None
    resolution: int | None = Field(default=None, ge=1)
    metadata_path: str | None = None
    max_windows: int | None = Field(default=None, ge=1, le=4096)
    rc_average: bool | None = None
    device: str | None = None
    amp_dtype: str | None = None
    batch_size: int | None = Field(default=None, ge=1, le=1024)
    stride: int | None = Field(default=None, ge=1)
    names: list[NameStr] | None = None
    allow_unsafe_pickle: bool = False


class ModelUpdateRequest(BaseModel):
    rc_average: bool | None = None
    stride: int | None = Field(default=None, ge=1)
    batch_size: int | None = Field(default=None, ge=1, le=1024)
    cond: int | str | None = None
    track_idx: int | None = Field(default=None, ge=0)
    group_idx: int | None = Field(default=None, ge=0)
    organism: str | None = None
    in_window: int | None = Field(default=None, ge=2048)
    out_span: int | None = Field(default=None, ge=128)
    resolution: int | None = Field(default=None, ge=1)
    max_windows: int | None = Field(default=None, ge=1, le=4096)


class ModelVTrackCreateRequest(BaseModel):
    head: NameStr | None = None
    heads: list[NameStr] | None = None
    name: NameStr | None = None
    func: str = "avg"
    stride: int | None = None
    edit_id: str | None = None
    anchor: str | None = None
    sshift: int = 0
    eshift: int = 0


class ModelCacheClearRequest(BaseModel):
    reset_stats: bool = False


class ModelSettingsRequest(BaseModel):
    max_model_windows: int = Field(..., ge=1, le=4096)


class SeqEditCreateRequest(BaseModel):
    name: NameStr | None = None
    edit_id: NameStr | None = None
    anchor: str | None = "center"
    ops: list[dict[str, Any]]


class FragmentDiscoverRequest(BaseModel):
    path: str


class DbDiscoverRequest(BaseModel):
    path: str


class DatasetPathRequest(BaseModel):
    path: str


class DbSwitchRequest(BaseModel):
    db_path: str
    datasets: list[str] = Field(default_factory=list)


class FragmentLoadRequest(BaseModel):
    path: str
    alias: NameStr | None = None
    names: list[NameStr] | None = None


class FragmentTrackQuerySpec(BaseModel):
    id: NameStr
    alias: NameStr
    feature: NameStr = "cuts"
    min_len: int = Field(default=20, ge=0)
    max_len: int = Field(default=300, ge=1)
    render_mode: NameStr = "auto"


class FragmentBatchQueryRequest(BaseModel):
    chrom: str
    start: int
    end: int
    width_px: int = Field(default=1000, ge=200, le=6000)
    tracks: list[FragmentTrackQuerySpec] = Field(default_factory=list, max_length=256)


class Model2DTrackQuerySpec(BaseModel):
    id: NameStr
    model_alias: NameStr
    feature: NameStr = "cuts"
    min_len: int = Field(default=20, ge=0)
    max_len: int = Field(default=300, ge=1)
    bias_free: bool = False
    scale: NameStr = "expected"
    edit_id: NameStr | None = None
    diff_mode: bool = False


class Model2DBatchQueryRequest(BaseModel):
    chrom: str
    start: int
    end: int
    width_px: int = Field(default=1000, ge=200, le=6000)
    tracks: list[Model2DTrackQuerySpec] = Field(default_factory=list, max_length=256)


class HicTrackQuerySpec(BaseModel):
    id: NameStr
    kind: NameStr = "misha_2d"  # "misha_2d" | "hic" | "model_hic"
    track: NameStr | None = None
    binsize: int | str | None = "auto"
    func: NameStr = "auto"
    norm: NameStr = "none"  # "none" | "oe"
    max_dist: int | str | None = None
    model_alias: NameStr | None = None
    head: NameStr | None = None
    edit_id: NameStr | None = None
    diff_mode: bool = False


class HicBatchQueryRequest(BaseModel):
    chrom: str
    start: int
    end: int
    width_px: int = Field(default=1000, ge=200, le=6000)
    tracks: list[HicTrackQuerySpec] = Field(default_factory=list, max_length=64)


class MotifDiscoverRequest(BaseModel):
    path: str


class MotifLoadRequest(BaseModel):
    path: str
    alias: NameStr | None = None


class MotifImportRequest(BaseModel):
    content: str = Field(..., min_length=1, max_length=MAX_MOTIF_COLLECTION_CHARS)
    name: NameStr | None = None
    filename: NameStr | None = None
    fmt: NameStr | None = None


class MotifPromoteRequest(BaseModel):
    collection_id: NameStr
    label: NameStr


class MoodspyScanRequest(BaseModel):
    chrom: NameStr
    start: int = Field(..., ge=0)
    end: int = Field(..., ge=1)
    pssm_ids: list[NameStr] = Field(default_factory=list, max_length=2_000)
    collection_id: NameStr | None = None
    motif_labels: list[NameStr] | None = Field(default=None, max_length=5_000)
    p_cutoff: float = Field(default=5e-5, ge=1e-10, le=0.1, allow_inf_nan=False)
    bg: str | list[float] = "even"
    remove_overlaps: NameStr = "opposite"
    strand_mode: NameStr = "both"
    max_hits: int = Field(default=2000, ge=1, le=5000)


def create_app(
    db_path: str | Path,
    datasets: list[str] | None = None,
    allowed_hosts: list[str] | None = None,
    initial_config: str | Path | None = None,
    *,
    pymisha_nn_dir: str | None = None,
    cuthead_pkg_dir: str | None = None,
    allow_runtime_model_load: bool = True,
    allow_runtime_frag_load: bool | None = None,
    models_root: str | Path | None = None,
    max_model_windows: int = 128,
    default_model_batch_size: int = 32,
    default_model_device: str = "auto",
    default_model_amp: str | None = "auto",
    allow_unsafe_pickle: bool = False,
    initial_models: dict[str, Any] | None = None,
    initial_model_specs: list[dict[str, Any]] | None = None,
    frags_root: str | Path | None = None,
    initial_frag_stores: list[tuple[str | None, str | Path]] | None = None,
    moodspy_dir: str | None = None,
    allow_runtime_motifs_load: bool | None = None,
    motifs_root: str | Path | None = None,
    initial_motif_collections: list[tuple[str | None, str | Path]] | None = None,
    allow_runtime_db_switch: bool = True,
    db_root: str | Path | None = None,
    auth_token: str | None = None,
    heavy_query_timeout: float | None = DEFAULT_HEAVY_QUERY_TIMEOUT,
) -> FastAPI:
    """Build the app. ``allowed_hosts=None`` means localhost only; ``["*"]`` disables the check.

    With ``auth_token`` set, every HTTP request must carry it (see ``TokenAuthMiddleware``).
    ``heavy_query_timeout`` is in seconds; ``0`` or ``None`` removes the limit.
    """
    if auth_token is not None and not is_valid_auth_token(auth_token):
        raise ValueError("auth_token must be non-empty and use only A-Z a-z 0-9 . _ ~ -")
    engine = MishaEngine(
        db_path=db_path,
        datasets=datasets,
        pymisha_nn_dir=pymisha_nn_dir,
        cuthead_pkg_dir=cuthead_pkg_dir,
        allow_runtime_model_load=allow_runtime_model_load,
        allow_runtime_frag_load=allow_runtime_frag_load,
        models_root=models_root,
        max_model_windows=max_model_windows,
        default_model_batch_size=default_model_batch_size,
        default_model_device=default_model_device,
        default_model_amp=default_model_amp,
        allow_unsafe_pickle=allow_unsafe_pickle,
        frags_root=frags_root,
        initial_frag_stores=initial_frag_stores,
        moodspy_dir=moodspy_dir,
        allow_runtime_motifs_load=allow_runtime_motifs_load,
        motifs_root=motifs_root,
        initial_motif_collections=initial_motif_collections,
        allow_runtime_db_switch=allow_runtime_db_switch,
        db_root=db_root,
        heavy_query_timeout=heavy_query_timeout,
    )
    # Launch-time models are loaded here (not in MishaEngine) so a failure names the model.
    for alias, obj in (initial_models or {}).items():
        try:
            engine.register_model_object(alias, obj)
        except Exception as exc:
            engine.shutdown()
            raise ModelStartupError(
                f"Failed to load model '{alias}': {type(exc).__name__}: {exc}"
            ) from exc
    for spec in initial_model_specs or []:
        try:
            engine.load_model(from_cli=True, **spec)
        except Exception as exc:
            engine.shutdown()
            label = spec.get("alias") or spec.get("path")
            raise ModelStartupError(
                f"Failed to load model '{label}' (adapter={spec.get('adapter')}, "
                f"path={spec.get('path')}): {type(exc).__name__}: {exc}"
            ) from exc

    initial_session: dict[str, Any] | None = None
    initial_warnings: list[str] = []
    initial_session_db_path: str | None = None
    if initial_config is not None:
        cfg_path = Path(initial_config).expanduser().resolve()
        parsed_cfg = import_misha_browser_yaml(cfg_path.read_text(encoding="utf-8"), engine)
        initial_session = parsed_cfg["session"]
        initial_warnings = parsed_cfg["warnings"]
        initial_session_db_path = engine.db_path

    @asynccontextmanager
    async def lifespan(_app: FastAPI):
        engine.warm_worker()
        try:
            yield
        finally:
            engine.shutdown()

    app_kwargs: dict[str, Any] = {
        "title": "Misha Genome Browser",
        "version": __version__,
        "lifespan": lifespan,
    }
    if "telemetry" in inspect.signature(FastAPI.__init__).parameters:
        app_kwargs["telemetry"] = {
            "tracing": False,
            "metrics": False,
            "logs": False,
            "operation_spans": False,
            "exclude": lambda _scope: True,
        }

    app = FastAPI(**app_kwargs)
    app.state.engine = engine
    session_lock = threading.Lock()
    session_gen = 0
    app.state.initial_session = initial_session
    app.state.initial_warnings = initial_warnings
    # GZip dramatically shrinks /api/meta on large DBs (e.g. 160k tracks: ~20 MB -> ~0.6 MB)
    # as well as /api/signals and /api/genes payloads.
    app.add_middleware(GZipMiddleware, minimum_size=1000)
    # Block cross-site state-changing browser requests (CSRF) even when Host is trusted.
    app.add_middleware(SameOriginCSRFMiddleware)
    # The last middleware added runs first: TrustedHost -> token auth -> CSRF -> GZip.
    if auth_token is not None:
        app.add_middleware(TokenAuthMiddleware, token=auth_token)
    hosts = allowed_hosts if allowed_hosts is not None else DEFAULT_ALLOWED_HOSTS
    if "*" not in hosts:
        app.add_middleware(TrustedHostMiddleware, allowed_hosts=hosts)

    def internal_error(where: str) -> HTTPException:
        # Call from an except block: the traceback goes to the server log, not to the client.
        logger.exception("Unexpected error in %s", where)
        return HTTPException(
            status_code=500,
            detail=f"Internal server error in {where}; see the server log for details.",
        )

    def view_token(client: str | None, seq: int | None):
        return engine.note_view_request(client, seq)

    def stale(exc: StaleRequestError) -> HTTPException:
        # 409: the browser already moved on; it aborts/ignores these responses.
        return HTTPException(status_code=409, detail=str(exc))

    def heavy_timeout(exc: HeavyQueryTimeout) -> HTTPException:
        status = 503 if "still busy" in str(exc).lower() else 504
        return HTTPException(status_code=status, detail=str(exc))

    @app.get("/api/meta")
    def api_meta() -> dict[str, Any]:
        with session_lock:
            meta_gen = session_gen
            local_session = initial_session
            local_warnings = list(initial_warnings)
            local_db_path = initial_session_db_path
        meta = engine.get_metadata()
        with session_lock:
            if (
                meta_gen == session_gen
                and local_session is not None
                and meta.get("db_path") == local_db_path
            ):
                meta["initial_session"] = local_session
                meta["initial_warnings"] = local_warnings
        return meta

    @app.post("/api/config/export-yaml")
    def api_export_yaml(req: YamlExportRequest) -> dict[str, Any]:
        try:
            ctx = engine.get_export_context()
            yaml_str = export_misha_browser_yaml(
                req.session,
                db_path=ctx["db_path"],
                genome=ctx["genome_name"],
                gene_sets={
                    "exons": ctx["exons_set"],
                    "tss": ctx["tss_set"],
                    "label_field": ctx["gene_label_col"],
                },
                cytoband_set=ctx["cytoband_set"],
            )
            return {
                "yaml": yaml_str,
                "filename": f"misha_browser_{ctx['genome_name'] or 'view'}.yaml",
            }
        except (ValueError, TypeError, KeyError) as exc:
            raise HTTPException(status_code=400, detail=str(exc))

    @app.post("/api/config/import-yaml")
    def api_import_yaml(req: YamlImportRequest) -> dict[str, Any]:
        try:
            return import_misha_browser_yaml(req.yaml, engine)
        except (ValueError, TypeError, KeyError, yaml.YAMLError) as exc:
            raise HTTPException(status_code=400, detail=str(exc))

    @app.post("/api/reload")
    def api_reload() -> dict[str, Any]:
        try:
            return engine.reload_db()
        except (ValueError, RuntimeError, OSError) as exc:
            raise HTTPException(status_code=400, detail=str(exc))

    @app.get("/api/db")
    def api_get_db() -> dict[str, Any]:
        return {"db_caps": engine.get_db_capabilities()}

    @app.post("/api/db/discover")
    def api_discover_dbs(req: DbDiscoverRequest) -> dict[str, Any]:
        try:
            return engine.discover_dbs_in_dir(req.path)
        except PermissionError as exc:
            raise HTTPException(status_code=403, detail=str(exc))
        except (FileNotFoundError, ValueError, RuntimeError, OSError) as exc:
            raise HTTPException(status_code=400, detail=str(exc))

    @app.post("/api/datasets/load")
    def api_load_dataset(req: DatasetPathRequest) -> dict[str, Any]:
        try:
            return engine.load_dataset(req.path)
        except PermissionError as exc:
            raise HTTPException(status_code=403, detail=str(exc))
        except (FileNotFoundError, ValueError, RuntimeError, OSError) as exc:
            raise HTTPException(status_code=400, detail=str(exc))

    @app.post("/api/datasets/unload")
    def api_unload_dataset(req: DatasetPathRequest) -> dict[str, Any]:
        try:
            return engine.unload_dataset(req.path)
        except PermissionError as exc:
            raise HTTPException(status_code=403, detail=str(exc))
        except (FileNotFoundError, ValueError, RuntimeError, OSError) as exc:
            raise HTTPException(status_code=400, detail=str(exc))

    @app.post("/api/db/switch")
    def api_switch_db(req: DbSwitchRequest) -> dict[str, Any]:
        nonlocal initial_session, initial_warnings, initial_session_db_path, session_gen
        try:
            meta = engine.switch_db(req.db_path, req.datasets)
            with session_lock:
                session_gen += 1
                initial_session = None
                initial_warnings = []
                initial_session_db_path = None
                app.state.initial_session = None
                app.state.initial_warnings = []
            return meta
        except PermissionError as exc:
            raise HTTPException(status_code=403, detail=str(exc))
        except (FileNotFoundError, ValueError, RuntimeError, OSError) as exc:
            raise HTTPException(status_code=400, detail=str(exc))

    @app.get("/api/track/{track_name:path}")
    def api_track_info(track_name: str) -> dict[str, Any]:
        try:
            return engine.get_track_info(track_name)
        except (KeyError, FileNotFoundError, ValueError, RuntimeError) as exc:
            raise HTTPException(status_code=404, detail=str(exc))

    @app.post("/api/signals")
    def api_signals(
        req: SignalsQueryRequest,
        x_view_client: str | None = Header(default=None),
        x_view_seq: int | None = Header(default=None, alias="X-View-Seq", ge=0),
    ) -> dict[str, Any]:
        token = view_token(x_view_client, x_view_seq)
        try:
            return engine.query_signals(
                chrom=req.chrom,
                start=req.start,
                end=req.end,
                width_px=req.width_px,
                tracks=[t.model_dump() for t in req.tracks],
                view_token=token,
            )
        except StaleRequestError as exc:
            raise stale(exc)
        except ValueError as exc:
            raise HTTPException(status_code=400, detail=str(exc))
        except Exception:
            raise internal_error("/api/signals")

    @app.get("/api/sequence")
    def api_sequence(
        chrom: str = Query(...),
        start: int = Query(...),
        end: int = Query(...),
        x_view_client: str | None = Header(default=None),
        x_view_seq: int | None = Header(default=None, alias="X-View-Seq", ge=0),
    ) -> dict[str, Any]:
        token = view_token(x_view_client, x_view_seq)
        try:
            return engine.query_sequence(chrom, start, end, view_token=token)
        except StaleRequestError as exc:
            raise stale(exc)
        except ValueError as exc:
            raise HTTPException(status_code=400, detail=str(exc))

    @app.get("/api/cytobands")
    def api_cytobands(chrom: str = Query(...)) -> dict[str, Any]:
        try:
            return engine.query_cytobands(chrom)
        except ValueError as exc:
            raise HTTPException(status_code=400, detail=str(exc))

    @app.get("/api/genes")
    def api_genes(
        chrom: str = Query(...),
        start: int = Query(...),
        end: int = Query(...),
        collapse: bool = Query(default=True),
        x_view_client: str | None = Header(default=None),
        x_view_seq: int | None = Header(default=None, alias="X-View-Seq", ge=0),
    ) -> dict[str, Any]:
        token = view_token(x_view_client, x_view_seq)
        try:
            engine.check_view(token)
            return engine.query_genes(chrom, start, end, collapse_isoforms=collapse, view_token=token)
        except StaleRequestError as exc:
            raise stale(exc)
        except ValueError as exc:
            raise HTTPException(status_code=400, detail=str(exc))

    @app.get("/api/intervals")
    def api_intervals(
        name: str = Query(..., max_length=MAX_NAME_CHARS),
        chrom: str = Query(...),
        start: int = Query(...),
        end: int = Query(...),
        x_view_client: str | None = Header(default=None),
        x_view_seq: int | None = Header(default=None, alias="X-View-Seq", ge=0),
    ) -> dict[str, Any]:
        token = view_token(x_view_client, x_view_seq)
        try:
            engine.check_view(token)
            return engine.query_intervals(name, chrom, start, end, view_token=token)
        except StaleRequestError as exc:
            raise stale(exc)
        except ValueError as exc:
            raise HTTPException(status_code=400, detail=str(exc))

    @app.get("/api/search")
    def api_search(
        q: str = Query(..., min_length=1, max_length=MAX_NAME_CHARS),
        limit: int = Query(default=20, ge=1, le=50),
    ) -> dict[str, Any]:
        try:
            return {"query": q, "results": engine.search_genes(q, limit=limit)}
        except StaleRequestError as exc:
            raise stale(exc)
        except (ValueError, RuntimeError) as exc:
            raise HTTPException(status_code=400, detail=str(exc))

    @app.get("/api/vtracks")
    def api_list_vtracks() -> dict[str, Any]:
        return {"vtracks": engine.list_vtracks()}

    @app.post("/api/vtracks")
    def api_create_vtrack(req: VTrackCreateRequest) -> dict[str, Any]:
        try:
            vt = engine.create_vtrack(
                name=req.name,
                src=req.src,
                func=req.func,
                sshift=req.sshift,
                eshift=req.eshift,
                params=req.params,
                kmer=req.kmer,
                strand=req.strand,
            )
            return {"vtrack": vt, "vtracks": engine.list_vtracks()}
        except (ValueError, RuntimeError) as exc:
            raise HTTPException(status_code=400, detail=str(exc))

    @app.delete("/api/vtracks/{name}")
    def api_delete_vtrack(name: str) -> dict[str, Any]:
        was_model_vt = any(v["name"] == name for v in engine.list_model_vtracks())
        removed = engine.delete_vtrack(name)
        if not removed:
            raise HTTPException(status_code=404, detail=f"Virtual track not found: {name}")
        resp: dict[str, Any] = {"deleted": name, "vtracks": engine.list_vtracks()}
        if was_model_vt:
            resp["model_vtracks"] = engine.list_model_vtracks()
            resp["models"] = engine.list_models()
        return resp

    @app.post("/api/quantile")
    def api_quantile(req: QuantileRequest) -> dict[str, Any]:
        try:
            return engine.query_quantile(
                expr=req.expr,
                percentile=req.percentile,
                chrom=req.chrom,
                nan_as_zero=req.nan_as_zero,
                iterator=req.iterator,
            )
        except HeavyQueryTimeout as exc:
            raise heavy_timeout(exc)
        except StaleRequestError as exc:
            raise stale(exc)
        except (ValueError, RuntimeError) as exc:
            raise HTTPException(status_code=400, detail=str(exc))

    @app.post("/api/screen")
    def api_screen(req: ScreenRequest) -> dict[str, Any]:
        try:
            return engine.query_screen(
                expr=req.expr,
                chrom=req.chrom,
                iterator=req.iterator,
                max_regions=req.max_regions,
                rank_track=req.rank_track,
            )
        except HeavyQueryTimeout as exc:
            raise heavy_timeout(exc)
        except StaleRequestError as exc:
            raise stale(exc)
        except (ValueError, RuntimeError) as exc:
            raise HTTPException(status_code=400, detail=str(exc))

    @app.get("/api/pssms")
    def api_list_pssms() -> dict[str, Any]:
        return {"pssms": engine.list_pssms()}

    @app.post("/api/pssms")
    def api_create_pssm(req: PssmCreateRequest) -> dict[str, Any]:
        try:
            created = engine.add_pssm(
                fmt=req.fmt,
                content=req.content,
                name=req.name,
                prior=req.prior,
            )
            return {"created": created, "pssms": engine.list_pssms()}
        except (ValueError, RuntimeError) as exc:
            raise HTTPException(status_code=400, detail=str(exc))

    @app.delete("/api/pssms/{pssm_id}")
    def api_delete_pssm(pssm_id: str) -> dict[str, Any]:
        removed = engine.delete_pssm(pssm_id)
        if not removed:
            raise HTTPException(status_code=404, detail=f"PSSM not found: {pssm_id}")
        return {"deleted": pssm_id, "pssms": engine.list_pssms()}

    @app.get("/api/pssm/hits")
    def api_pssm_hits(
        pssm_id: str = Query(...),
        chrom: str = Query(...),
        start: int = Query(...),
        end: int = Query(...),
        rel_thresh: float = Query(default=0.82, ge=0.0, le=1.0, allow_inf_nan=False),
        prior: float | None = Query(default=None, gt=0.0, lt=0.5, allow_inf_nan=False),
        strand_mode: str = Query(default="both"),
        x_view_client: str | None = Header(default=None),
        x_view_seq: int | None = Header(default=None, alias="X-View-Seq", ge=0),
    ) -> dict[str, Any]:
        token = view_token(x_view_client, x_view_seq)
        try:
            return engine.query_pssm_hits(
                pssm_id=pssm_id,
                chrom=chrom,
                start=start,
                end=end,
                rel_thresh=rel_thresh,
                prior=prior,
                strand_mode=strand_mode,
                view_token=token,
            )
        except StaleRequestError as exc:
            raise stale(exc)
        except ValueError as exc:
            raise HTTPException(status_code=400, detail=str(exc))
        except Exception:
            raise internal_error("/api/pssm/hits")

    @app.get("/api/models")
    def api_list_models() -> dict[str, Any]:
        return {
            "ml": engine.get_ml_capabilities(),
            "models": engine.list_models(),
            "model_vtracks": engine.list_model_vtracks(),
            "seq_edits": engine.list_seq_edits(),
        }

    @app.post("/api/models/discover")
    def api_discover_models(req: ModelDiscoverRequest) -> dict[str, Any]:
        try:
            return engine.discover_models_in_dir(req.path, from_cli=False)
        except PermissionError as exc:
            raise HTTPException(status_code=403, detail=str(exc))
        except FileNotFoundError as exc:
            raise HTTPException(status_code=404, detail=str(exc))
        except (ValueError, RuntimeError, OSError) as exc:
            raise HTTPException(status_code=400, detail=str(exc))

    @app.post("/api/models/load")
    def api_load_model(req: ModelLoadRequest) -> dict[str, Any]:
        try:
            loaded = engine.load_model(
                adapter=req.adapter,
                path=req.path,
                alias=req.alias,
                cond=req.cond,
                bias_center=req.bias_center,
                track_idx=req.track_idx,
                group_idx=req.group_idx,
                in_window=req.in_window,
                out_window=req.out_window,
                out_span=req.out_span,
                organism=req.organism,
                resolution=req.resolution,
                metadata_path=req.metadata_path,
                max_windows=req.max_windows,
                rc_average=req.rc_average,
                device=req.device,
                amp_dtype=req.amp_dtype,
                batch_size=req.batch_size,
                stride=req.stride,
                names=req.names,
                allow_unsafe_pickle=req.allow_unsafe_pickle,
                from_cli=False,
            )
            return {
                "loaded": loaded,
                "models": engine.list_models(),
                "model_vtracks": engine.list_model_vtracks(),
            }
        except PermissionError as exc:
            raise HTTPException(status_code=403, detail=str(exc))
        except FileNotFoundError as exc:
            raise HTTPException(status_code=404, detail=str(exc))
        except (ValueError, RuntimeError, OSError) as exc:
            raise HTTPException(status_code=400, detail=str(exc))

    @app.post("/api/models/cache/clear")
    def api_clear_model_cache(req: ModelCacheClearRequest | None = None) -> dict[str, Any]:
        reset_stats = bool(req.reset_stats) if req is not None else False
        return engine.clear_model_cache(reset_stats=reset_stats)

    @app.post("/api/models/settings")
    def api_model_settings(req: ModelSettingsRequest) -> dict[str, Any]:
        n = engine.set_max_model_windows(req.max_model_windows)
        return {
            "max_model_windows": n,
            "ml": engine.get_ml_capabilities(),
            "models": engine.list_models(),
        }

    @app.post("/api/models/vplot2d")
    def api_model_vplot2d(
        req: Model2DBatchQueryRequest,
        x_view_client: str | None = Header(default=None),
        x_view_seq: int | None = Header(default=None, alias="X-View-Seq", ge=0),
    ) -> dict[str, Any]:
        tok = view_token(x_view_client, x_view_seq)
        try:
            return engine.query_model_2d(
                req.chrom,
                req.start,
                req.end,
                [t.model_dump() for t in req.tracks],
                width_px=req.width_px,
                view_token=tok,
            )
        except StaleRequestError as exc:
            raise stale(exc)
        except PermissionError as exc:
            raise HTTPException(status_code=403, detail=str(exc))
        except FileNotFoundError as exc:
            raise HTTPException(status_code=404, detail=str(exc))
        except (ValueError, RuntimeError) as exc:
            raise HTTPException(status_code=400, detail=str(exc))
        except Exception:
            raise internal_error("/api/models/vplot2d")

    @app.post("/api/hic")
    def api_hic(
        req: HicBatchQueryRequest,
        x_view_client: str | None = Header(default=None),
        x_view_seq: int | None = Header(default=None, alias="X-View-Seq", ge=0),
    ) -> dict[str, Any]:
        tok = view_token(x_view_client, x_view_seq)
        try:
            return engine.query_hic(
                req.chrom,
                req.start,
                req.end,
                [t.model_dump() for t in req.tracks],
                width_px=req.width_px,
                view_token=tok,
            )
        except StaleRequestError as exc:
            raise stale(exc)
        except (ValueError, RuntimeError) as exc:
            raise HTTPException(status_code=400, detail=str(exc))
        except Exception:
            raise internal_error("/api/hic")

    @app.patch("/api/models/{alias}")
    def api_update_model(alias: str, req: ModelUpdateRequest) -> dict[str, Any]:
        try:
            updated = engine.update_model(
                alias,
                rc_average=req.rc_average,
                stride=req.stride,
                batch_size=req.batch_size,
                cond=req.cond,
                track_idx=req.track_idx,
                group_idx=req.group_idx,
                organism=req.organism,
                in_window=req.in_window,
                out_span=req.out_span,
                resolution=req.resolution,
                max_windows=req.max_windows,
            )
            return {
                "model": updated,
                "models": engine.list_models(),
                "model_vtracks": engine.list_model_vtracks(),
            }
        except (ValueError, RuntimeError) as exc:
            raise HTTPException(status_code=400, detail=str(exc))

    @app.delete("/api/models/{alias}")
    def api_unload_model(alias: str) -> dict[str, Any]:
        removed = engine.unload_model(alias)
        if not removed:
            raise HTTPException(status_code=404, detail=f"Model not found: {alias}")
        return {
            "deleted": alias,
            "models": engine.list_models(),
            "model_vtracks": engine.list_model_vtracks(),
        }

    @app.post("/api/models/{alias}/vtracks")
    def api_create_model_vtracks(alias: str, req: ModelVTrackCreateRequest) -> dict[str, Any]:
        existing_names = {v["name"] for v in engine.list_model_vtracks()}
        created = []
        created_new_names: list[str] = []
        try:
            head_list = list(req.heads) if req.heads else ([req.head] if req.head else [])
            if not head_list:
                raise ValueError("Provide 'head' or 'heads'.")
            for h in head_list:
                vt = engine.register_model_vtrack(
                    model_alias=alias,
                    head=h,
                    name=req.name if len(head_list) == 1 else None,
                    func=req.func,
                    stride=req.stride,
                    edit_id=req.edit_id,
                    anchor=req.anchor,
                    sshift=req.sshift,
                    eshift=req.eshift,
                )
                created.append(vt)
                vt_name = vt["name"]
                if vt_name not in existing_names and vt_name not in created_new_names:
                    created_new_names.append(vt_name)
            return {
                "created": created,
                "models": engine.list_models(),
                "model_vtracks": engine.list_model_vtracks(),
            }
        except Exception as exc:
            for nm in created_new_names:
                try:
                    engine.delete_vtrack(nm)
                except Exception:
                    pass
            if isinstance(exc, (ValueError, RuntimeError)):
                raise HTTPException(status_code=400, detail=str(exc))
            raise internal_error("model virtual track creation")

    @app.get("/api/edits")
    def api_list_edits() -> dict[str, Any]:
        return {"seq_edits": engine.list_seq_edits()}

    @app.post("/api/edits")
    def api_create_edit(req: SeqEditCreateRequest) -> dict[str, Any]:
        try:
            ed = engine.create_seq_edit(
                ops=req.ops,
                name=req.name,
                anchor=req.anchor,
                edit_id=req.edit_id,
            )
            return {
                "edit": ed,
                "seq_edits": engine.list_seq_edits(),
                "models": engine.list_models(),
                "model_vtracks": engine.list_model_vtracks(),
            }
        except (ValueError, RuntimeError) as exc:
            raise HTTPException(status_code=400, detail=str(exc))

    @app.delete("/api/edits/{edit_id}")
    def api_delete_edit(edit_id: str) -> dict[str, Any]:
        removed = engine.delete_seq_edit(edit_id)
        if not removed:
            raise HTTPException(status_code=404, detail=f"Sequence edit not found: {edit_id}")
        return {
            "deleted": edit_id,
            "seq_edits": engine.list_seq_edits(),
            "models": engine.list_models(),
            "model_vtracks": engine.list_model_vtracks(),
        }

    # ------------------------------------------------------------------
    # 2D Fragment Stores (pyvplot .frags.npz)
    # ------------------------------------------------------------------

    @app.get("/api/fragments")
    def api_list_fragments() -> dict[str, Any]:
        return {
            "fragment_caps": engine.get_fragment_capabilities(),
            "fragments": engine.list_fragment_stores(),
        }

    @app.post("/api/fragments/discover")
    def api_discover_fragments(req: FragmentDiscoverRequest) -> dict[str, Any]:
        try:
            return engine.discover_fragment_stores(req.path)
        except PermissionError as exc:
            raise HTTPException(status_code=403, detail=str(exc))
        except FileNotFoundError as exc:
            raise HTTPException(status_code=404, detail=str(exc))
        except (ValueError, RuntimeError, OSError) as exc:
            raise HTTPException(status_code=400, detail=str(exc))

    @app.post("/api/fragments/load")
    def api_load_fragments(req: FragmentLoadRequest) -> dict[str, Any]:
        try:
            loaded = engine.load_fragment_store(
                req.path,
                alias=req.alias,
                names=req.names,
                check_policy=True,
            )
            return {
                "loaded": loaded,
                "fragments": engine.list_fragment_stores(),
            }
        except PermissionError as exc:
            raise HTTPException(status_code=403, detail=str(exc))
        except FileNotFoundError as exc:
            raise HTTPException(status_code=404, detail=str(exc))
        except (ValueError, RuntimeError, OSError) as exc:
            raise HTTPException(status_code=400, detail=str(exc))

    @app.delete("/api/fragments/{alias}")
    def api_unload_fragment(alias: str) -> dict[str, Any]:
        removed = engine.unload_fragment_store(alias)
        if not removed:
            raise HTTPException(status_code=404, detail=f"Fragment store not found: {alias}")
        return {
            "deleted": alias,
            "fragments": engine.list_fragment_stores(),
        }

    @app.post("/api/fragments/query")
    def api_query_fragments(
        req: FragmentBatchQueryRequest,
        x_view_client: str | None = Header(default=None),
        x_view_seq: int | None = Header(default=None, alias="X-View-Seq", ge=0),
    ) -> dict[str, Any]:
        tok = view_token(x_view_client, x_view_seq)
        try:
            return engine.query_fragments(
                req.chrom,
                req.start,
                req.end,
                [t.model_dump() for t in req.tracks],
                width_px=req.width_px,
                view_token=tok,
            )
        except StaleRequestError as exc:
            raise stale(exc)
        except (ValueError, RuntimeError) as exc:
            raise HTTPException(status_code=400, detail=str(exc))
        except Exception:
            raise internal_error("/api/fragments/query")

    # ------------------------------------------------------------------
    # Moodspy motif collections & region scanning
    # ------------------------------------------------------------------

    @app.get("/api/moodspy")
    def api_moodspy_info() -> dict[str, Any]:
        return {
            "moodspy": engine.get_moodspy_capabilities(),
            "collections": engine.list_motif_collections(),
        }

    @app.get("/api/moodspy/collections")
    def api_list_motif_collections() -> dict[str, Any]:
        return {"collections": engine.list_motif_collections()}

    @app.get("/api/moodspy/collections/{collection_id}/motifs")
    def api_list_collection_motifs(
        collection_id: str,
        q: str | None = Query(default=None, max_length=MAX_NAME_CHARS),
        limit: int = Query(default=2000, ge=1, le=10000),
    ) -> dict[str, Any]:
        try:
            return engine.list_collection_motifs(collection_id, query=q, limit=limit)
        except KeyError as exc:
            raise HTTPException(status_code=404, detail=str(exc))
        except ValueError as exc:
            raise HTTPException(status_code=400, detail=str(exc))

    @app.post("/api/moodspy/collections/discover")
    def api_discover_motif_files(req: MotifDiscoverRequest) -> dict[str, Any]:
        try:
            return engine.discover_motif_files(req.path)
        except PermissionError as exc:
            raise HTTPException(status_code=403, detail=str(exc))
        except FileNotFoundError as exc:
            raise HTTPException(status_code=404, detail=str(exc))
        except (ValueError, RuntimeError, OSError) as exc:
            raise HTTPException(status_code=400, detail=str(exc))

    @app.post("/api/moodspy/collections/load")
    def api_load_motif_collection(req: MotifLoadRequest) -> dict[str, Any]:
        try:
            loaded = engine.load_motif_collection_file(
                req.path,
                alias=req.alias,
                check_policy=True,
            )
            return {
                "loaded": loaded,
                "collections": engine.list_motif_collections(),
            }
        except PermissionError as exc:
            raise HTTPException(status_code=403, detail=str(exc))
        except FileNotFoundError as exc:
            raise HTTPException(status_code=404, detail=str(exc))
        except (ValueError, RuntimeError, ImportError, OSError) as exc:
            raise HTTPException(status_code=400, detail=str(exc))

    @app.post("/api/moodspy/collections/import")
    def api_import_motif_collection(req: MotifImportRequest) -> dict[str, Any]:
        try:
            loaded = engine.import_motif_collection_text(
                content=req.content,
                name=req.name,
                filename=req.filename,
                fmt=req.fmt,
            )
            return {
                "loaded": loaded,
                "collections": engine.list_motif_collections(),
            }
        except (ValueError, RuntimeError, ImportError) as exc:
            raise HTTPException(status_code=400, detail=str(exc))

    @app.post("/api/moodspy/collections/promote")
    def api_promote_collection_motif(req: MotifPromoteRequest) -> dict[str, Any]:
        try:
            pssm = engine.promote_collection_motif_to_pssm(req.collection_id, req.label)
            return {
                "pssm": pssm,
                "pssms": engine.list_pssms(),
            }
        except KeyError as exc:
            raise HTTPException(status_code=404, detail=str(exc))
        except (ValueError, RuntimeError, ImportError) as exc:
            raise HTTPException(status_code=400, detail=str(exc))

    @app.delete("/api/moodspy/collections/{collection_id}")
    def api_delete_motif_collection(collection_id: str) -> dict[str, Any]:
        removed = engine.delete_motif_collection(collection_id)
        if not removed:
            raise HTTPException(status_code=404, detail=f"Motif collection not found: {collection_id}")
        return {
            "deleted": collection_id,
            "collections": engine.list_motif_collections(),
        }

    @app.post("/api/moodspy/scan")
    def api_moodspy_scan(
        req: MoodspyScanRequest,
        x_view_client: str | None = Header(default=None),
        x_view_seq: int | None = Header(default=None, alias="X-View-Seq", ge=0),
    ) -> dict[str, Any]:
        tok = view_token(x_view_client, x_view_seq)
        try:
            return engine.scan_region_moodspy(
                chrom=req.chrom,
                start=req.start,
                end=req.end,
                pssm_ids=req.pssm_ids,
                collection_id=req.collection_id,
                motif_labels=req.motif_labels,
                p_cutoff=req.p_cutoff,
                bg=req.bg,
                remove_overlaps=req.remove_overlaps,
                strand_mode=req.strand_mode,
                max_hits=req.max_hits,
                view_token=tok,
            )
        except StaleRequestError as exc:
            raise stale(exc)
        except KeyError as exc:
            raise HTTPException(status_code=404, detail=str(exc))
        except (ValueError, RuntimeError, ImportError) as exc:
            raise HTTPException(status_code=400, detail=str(exc))
        except Exception:
            raise internal_error("/api/moodspy/scan")

    app.mount("/static", StaticFiles(directory=str(STATIC_DIR)), name="static")

    def _asset_version(filename: str) -> str:
        data = (STATIC_DIR / filename).read_bytes()
        return hashlib.sha256(data).hexdigest()[:10]

    _static_asset_re = re.compile(r"/static/([A-Za-z0-9_.-]+\.(?:js|css))(?![A-Za-z0-9_.-])")

    @app.get("/")
    def index() -> HTMLResponse:
        # Inject content-hash cache busters on every local JS/CSS asset so browser
        # refreshes never pair a new index.html with stale cached modules or styles.
        html = (STATIC_DIR / "index.html").read_text(encoding="utf-8")

        def _stamp_asset(match: re.Match[str]) -> str:
            asset = match.group(1)
            if not (STATIC_DIR / asset).is_file():
                return match.group(0)
            return f"/static/{asset}?v={_asset_version(asset)}"

        html = _static_asset_re.sub(_stamp_asset, html)
        return HTMLResponse(
            content=html,
            headers={"Cache-Control": "no-store"},
        )

    return app
