"""FastAPI web server for misha-browser."""

from __future__ import annotations

import hashlib
import inspect
from contextlib import asynccontextmanager
from pathlib import Path
from typing import Any

from fastapi import FastAPI, Header, HTTPException, Query
from fastapi.responses import HTMLResponse
from fastapi.staticfiles import StaticFiles
from pydantic import BaseModel, Field
from starlette.middleware.gzip import GZipMiddleware
from starlette.middleware.trustedhost import TrustedHostMiddleware

from .engine import MishaEngine, StaleRequestError
from .yaml_interop import export_misha_browser_yaml, import_misha_browser_yaml


STATIC_DIR = Path(__file__).parent / "static"

# Host names accepted by default. Rejecting any other Host header blocks DNS-rebinding
# attacks, where a malicious web page points its own domain at 127.0.0.1 to reach this
# server. "testserver" is the Host used by FastAPI's TestClient.
DEFAULT_ALLOWED_HOSTS = ["localhost", "127.0.0.1", "::1", "[::1]", "testserver"]


class SignalTrackRequest(BaseModel):
    id: str
    kind: str = "track"  # "track" | "expr" | "pwm" | "heatmap"
    track: str | None = None
    tracks: list[str] | None = None
    expr: str | None = None
    pssm_id: str | None = None
    strand_mode: str = "bidirect"  # "bidirect" | "fwd" | "rev"
    prior: float | None = None
    rel_thresh: float | None = None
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
    tracks: list[SignalTrackRequest] = Field(default_factory=list)


class VTrackCreateRequest(BaseModel):
    name: str
    src: str | None = None
    func: str = "avg"
    sshift: int = 0
    eshift: int = 0
    params: Any = None
    kmer: str | None = None
    strand: int | None = None


class QuantileRequest(BaseModel):
    expr: str
    percentile: float = Field(default=0.99, ge=0.0, le=1.0)
    chrom: str | None = None
    nan_as_zero: bool = False
    iterator: int | None = None


class PssmCreateRequest(BaseModel):
    fmt: str = "iupac"  # "iupac" | "auto" | "jaspar" | "meme" | "homer" | "matrix"
    content: str
    name: str | None = None
    prior: float = Field(default=0.01, gt=0.0, lt=0.5)


class ScreenRequest(BaseModel):
    expr: str
    chrom: str | None = None
    iterator: int = Field(default=20, ge=1, le=1_000_000)
    max_regions: int = Field(default=500, ge=1, le=2_000)
    rank_track: str | None = None


class YamlExportRequest(BaseModel):
    session: dict[str, Any]


class YamlImportRequest(BaseModel):
    yaml: str


def create_app(
    db_path: str | Path,
    datasets: list[str] | None = None,
    allowed_hosts: list[str] | None = None,
    initial_config: str | Path | None = None,
) -> FastAPI:
    """Build the app. ``allowed_hosts=None`` means localhost only; ``["*"]`` disables the check."""
    engine = MishaEngine(db_path=db_path, datasets=datasets)

    initial_session: dict[str, Any] | None = None
    initial_warnings: list[str] = []
    if initial_config is not None:
        cfg_path = Path(initial_config).expanduser().resolve()
        parsed_cfg = import_misha_browser_yaml(cfg_path.read_text(encoding="utf-8"), engine)
        initial_session = parsed_cfg["session"]
        initial_warnings = parsed_cfg["warnings"]

    @asynccontextmanager
    async def lifespan(_app: FastAPI):
        engine.warm_worker()
        try:
            yield
        finally:
            engine.shutdown()

    app_kwargs: dict[str, Any] = {
        "title": "Misha Genome Browser",
        "version": "0.1.0",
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
    app.state.initial_session = initial_session
    app.state.initial_warnings = initial_warnings
    # GZip dramatically shrinks /api/meta on large DBs (e.g. 160k tracks: ~20 MB -> ~0.6 MB)
    # as well as /api/signals and /api/genes payloads.
    app.add_middleware(GZipMiddleware, minimum_size=1000)
    hosts = allowed_hosts if allowed_hosts is not None else DEFAULT_ALLOWED_HOSTS
    if "*" not in hosts:
        app.add_middleware(TrustedHostMiddleware, allowed_hosts=hosts)

    def view_token(client: str | None, seq: int | None):
        return engine.note_view_request(client, seq)

    def stale(exc: StaleRequestError) -> HTTPException:
        # 409: the browser already moved on; it aborts/ignores these responses.
        return HTTPException(status_code=409, detail=str(exc))

    @app.get("/api/meta")
    def api_meta() -> dict[str, Any]:
        meta = engine.get_metadata()
        if initial_session is not None:
            meta["initial_session"] = initial_session
            meta["initial_warnings"] = initial_warnings
        return meta

    @app.post("/api/config/export-yaml")
    def api_export_yaml(req: YamlExportRequest) -> dict[str, Any]:
        try:
            yaml_str = export_misha_browser_yaml(
                req.session,
                db_path=engine.db_path,
                genome=engine.genome_name,
                gene_sets={
                    "exons": engine.exons_set,
                    "tss": engine.tss_set,
                    "label_field": engine.gene_label_col,
                },
                cytoband_set=engine.cytoband_set,
            )
            return {
                "yaml": yaml_str,
                "filename": f"misha_browser_{engine.genome_name or 'view'}.yaml",
            }
        except Exception as exc:
            raise HTTPException(status_code=400, detail=str(exc))

    @app.post("/api/config/import-yaml")
    def api_import_yaml(req: YamlImportRequest) -> dict[str, Any]:
        try:
            return import_misha_browser_yaml(req.yaml, engine)
        except Exception as exc:
            raise HTTPException(status_code=400, detail=str(exc))

    @app.post("/api/reload")
    def api_reload() -> dict[str, Any]:
        return engine.reload_db()

    @app.get("/api/track/{track_name:path}")
    def api_track_info(track_name: str) -> dict[str, Any]:
        try:
            return engine.get_track_info(track_name)
        except Exception as exc:
            raise HTTPException(status_code=404, detail=str(exc))

    @app.post("/api/signals")
    def api_signals(
        req: SignalsQueryRequest,
        x_view_client: str | None = Header(default=None),
        x_view_seq: int | None = Header(default=None),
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
        except Exception as exc:
            raise HTTPException(status_code=500, detail=str(exc))

    @app.get("/api/sequence")
    def api_sequence(
        chrom: str = Query(...),
        start: int = Query(...),
        end: int = Query(...),
        x_view_client: str | None = Header(default=None),
        x_view_seq: int | None = Header(default=None),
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
    ) -> dict[str, Any]:
        try:
            return engine.query_genes(chrom, start, end, collapse_isoforms=collapse)
        except ValueError as exc:
            raise HTTPException(status_code=400, detail=str(exc))

    @app.get("/api/intervals")
    def api_intervals(
        name: str = Query(...),
        chrom: str = Query(...),
        start: int = Query(...),
        end: int = Query(...),
    ) -> dict[str, Any]:
        try:
            return engine.query_intervals(name, chrom, start, end)
        except ValueError as exc:
            raise HTTPException(status_code=400, detail=str(exc))

    @app.get("/api/search")
    def api_search(
        q: str = Query(..., min_length=1),
        limit: int = Query(default=20, ge=1, le=50),
    ) -> dict[str, Any]:
        try:
            return {"query": q, "results": engine.search_genes(q, limit=limit)}
        except ValueError as exc:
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
        except Exception as exc:
            raise HTTPException(status_code=400, detail=str(exc))

    @app.delete("/api/vtracks/{name}")
    def api_delete_vtrack(name: str) -> dict[str, Any]:
        removed = engine.delete_vtrack(name)
        if not removed:
            raise HTTPException(status_code=404, detail=f"Virtual track not found: {name}")
        return {"deleted": name, "vtracks": engine.list_vtracks()}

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
        except Exception as exc:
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
        except Exception as exc:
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
        except Exception as exc:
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
        rel_thresh: float = Query(default=0.82, ge=0.0, le=1.0),
        prior: float | None = Query(default=None),
        strand_mode: str = Query(default="both"),
        x_view_client: str | None = Header(default=None),
        x_view_seq: int | None = Header(default=None),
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
        except Exception as exc:
            raise HTTPException(status_code=500, detail=str(exc))

    app.mount("/static", StaticFiles(directory=str(STATIC_DIR)), name="static")

    def _asset_version(filename: str) -> str:
        data = (STATIC_DIR / filename).read_bytes()
        return hashlib.sha256(data).hexdigest()[:10]

    @app.get("/")
    def index() -> HTMLResponse:
        # Inject content-hash cache busters so browser refreshes never pair a new
        # index.html with a stale cached app.js / renderer.js / styles.css.
        html = (STATIC_DIR / "index.html").read_text(encoding="utf-8")
        for asset in ("styles.css", "renderer.js", "app.js"):
            html = html.replace(f"/static/{asset}", f"/static/{asset}?v={_asset_version(asset)}")
        return HTMLResponse(
            content=html,
            headers={"Cache-Control": "no-store"},
        )

    return app
