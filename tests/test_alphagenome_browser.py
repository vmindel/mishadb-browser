"""End-to-end tests for AlphaGenome integration in mishadb-browser."""

from __future__ import annotations

import asyncio
import json
from pathlib import Path
from typing import Any

import numpy as np
import pandas as pd
import pymisha as pm
import pytest
import torch
import torch.nn as nn

from misha_browser.cli import parse_args
from misha_browser.models import infer_organism_from_genome
from misha_browser.server import create_app


class _MiniHead(nn.Module):
    def __init__(self, num_tracks: int, resolutions: tuple[int, ...], offset: float = 0.0):
        super().__init__()
        self.num_tracks = num_tracks
        self.resolutions = sorted(resolutions)
        self.offset = offset

    def forward(self, emb_dict, organism_index, return_scaled=False, channels_last=True):
        out = {}
        org_shift = organism_index.float().view(-1, 1, 1) * 5.0
        for res in self.resolutions:
            if res not in emb_dict:
                continue
            emb = emb_dict[res]
            B, _, S = emb.shape
            ch = torch.arange(self.num_tracks, device=emb.device, dtype=torch.float32).view(1, -1, 1) * 0.05
            y = emb[:, 0:1, :].float().expand(B, self.num_tracks, S) + ch + org_shift + self.offset
            out[res] = y.transpose(1, 2) if channels_last else y
        return out


class _MiniSpliceClass(nn.Module):
    def forward(self, e1, organism_index, channels_last=True):
        B, _, S = e1.shape
        p = torch.full((B, 5, S), 0.2, device=e1.device, dtype=torch.float32)
        return {"logits": p, "probs": p.transpose(1, 2) if channels_last else p}


class _MiniAlphaGenome(nn.Module):
    def __init__(self) -> None:
        super().__init__()
        self.p = nn.Parameter(torch.zeros(1))
        self.heads = nn.ModuleDict(
            {
                "dnase": _MiniHead(3, (1, 128), 1.0),
                "atac": _MiniHead(2, (1, 128), 2.0),
                "chip_histone": _MiniHead(2, (128,), 3.0),
                "chip_tf": _MiniHead(2, (128,), 4.0),
                "rna_seq": _MiniHead(2, (1, 128), 5.0),
            }
        )
        self.splice_sites_classification_head = _MiniSpliceClass()
        self.splice_sites_usage_head = None

    def forward(self, dna_sequence, organism_index, *, embeddings_only=False, resolutions=None, channels_last=True, **kw):
        B, S, _ = dna_sequence.shape
        need_1bp = resolutions is None or 1 in resolutions
        a_ch = dna_sequence[:, :, 0]
        t_ch = dna_sequence[:, :, 3]
        e1 = torch.stack([a_ch, t_ch], dim=1)
        e128 = e1.view(B, 2, S // 128, 128).mean(dim=-1)
        out = {"embeddings_128bp": e128.transpose(1, 2) if channels_last else e128}
        if need_1bp:
            out["embeddings_1bp"] = e1.transpose(1, 2) if channels_last else e1
        return out


def _build_db(db_dir: Path) -> Path:
    (db_dir / "tracks").mkdir(parents=True, exist_ok=True)
    (db_dir / "seq").mkdir(parents=True, exist_ok=True)
    (db_dir / "chrom_sizes.txt").write_text("chr1\t16384\n", encoding="utf-8")
    (db_dir / "seq" / "chr1.seq").write_bytes((b"T" * 8192) + (b"A" * 8192))
    (db_dir / "genome_info.yaml").write_text("name: mm10\n", encoding="utf-8")
    pm.CONFIG["multitasking"] = False
    pm.gsetroot(str(db_dir))
    return db_dir


def _write_meta(path: Path, org: str) -> Path:
    rows = [
        {"track_index": 0, "track_name": "EFO:1 DNase-seq", "output_type": "dnase", "organism": org, "strand": ".", "ontology_curie": "EFO:1", "biosample_name": "ES-E14", "biosample_life_stage": "embryonic", "assay_title": "DNase-seq"},
        {"track_index": 1, "track_name": "UBERON:1 DNase-seq", "output_type": "dnase", "organism": org, "strand": ".", "ontology_curie": "UBERON:1", "biosample_name": "liver", "biosample_life_stage": "adult", "assay_title": "DNase-seq"},
        {"track_index": 2, "track_name": "Padding", "output_type": "dnase", "organism": org, "strand": "."},
        {"track_index": 0, "track_name": "UBERON:1 ATAC-seq", "output_type": "atac", "organism": org, "strand": ".", "ontology_curie": "UBERON:1", "biosample_name": "liver", "assay_title": "ATAC-seq"},
        {"track_index": 0, "track_name": "CL:1 H3K27ac", "output_type": "chip_histone", "organism": org, "strand": ".", "ontology_curie": "CL:1", "biosample_name": "myocyte", "histone_mark": "H3K27ac", "assay_title": "Histone ChIP-seq"},
        {"track_index": 0, "track_name": "CL:1 CTCF", "output_type": "chip_tf", "organism": org, "strand": ".", "ontology_curie": "CL:1", "biosample_name": "myocyte", "transcription_factor": "CTCF", "assay_title": "TF ChIP-seq"},
        {"track_index": 0, "track_name": "CL:1 RNA", "output_type": "rna_seq", "organism": org, "strand": "+", "ontology_curie": "CL:1", "biosample_name": "T-cell", "assay_title": "total RNA-seq"},
        {"track_index": 1, "track_name": "CL:1 RNA", "output_type": "rna_seq", "organism": org, "strand": "-", "ontology_curie": "CL:1", "biosample_name": "T-cell", "assay_title": "total RNA-seq"},
        {"track_index": 0, "track_name": "donor", "output_type": "splice_sites", "organism": org, "strand": "+"},
        {"track_index": 2, "track_name": "donor", "output_type": "splice_sites", "organism": org, "strand": "-"},
        {"track_index": 4, "track_name": "padding", "output_type": "splice_sites", "organism": org, "strand": "."},
    ]
    pd.DataFrame(rows).to_csv(path, sep="\t", index=False)
    return path


async def _req(app: Any, method: str, path: str, *, body_json: dict[str, Any] | None = None) -> tuple[int, dict[str, Any]]:
    raw_body = json.dumps(body_json).encode("utf-8") if body_json is not None else b""
    headers = [(b"host", b"127.0.0.1")]
    if body_json is not None:
        headers.append((b"content-type", b"application/json"))
    scope = {
        "type": "http",
        "asgi": {"version": "3.0"},
        "http_version": "1.1",
        "method": method.upper(),
        "scheme": "http",
        "path": path,
        "raw_path": path.encode("ascii"),
        "query_string": b"",
        "headers": headers,
        "client": ("127.0.0.1", 12345),
        "server": ("127.0.0.1", 8765),
    }
    sent = False
    status_code = 500
    chunks: list[bytes] = []

    async def receive():
        nonlocal sent
        if not sent:
            sent = True
            return {"type": "http.request", "body": raw_body, "more_body": False}
        return {"type": "http.disconnect"}

    async def send(msg):
        nonlocal status_code
        if msg["type"] == "http.response.start":
            status_code = msg["status"]
        elif msg["type"] == "http.response.body":
            chunks.append(msg.get("body", b""))

    await app(scope, receive, send)
    payload = json.loads(b"".join(chunks).decode("utf-8")) if chunks else {}
    return status_code, payload


def test_cli_alphagenome_args_and_organism_inference() -> None:
    args = parse_args(
        [
            "--db", "/tmp/db",
            "--alphagenome", "ag=/tmp/model_all_folds.safetensors",
            "--ag-organism", "mouse",
            "--ag-window", "131072",
            "--ag-resolution", "128",
            "--ag-rc-average",
        ]
    )
    assert args.alphagenome == ["ag=/tmp/model_all_folds.safetensors"]
    assert args.ag_organism == "mouse"
    assert args.ag_window == 131072
    assert args.ag_resolution == 128
    assert args.ag_rc_average is True

    assert infer_organism_from_genome("mm10", {"chr1": 195_471_971}) == "mouse"
    assert infer_organism_from_genome("hg38", {"chr1": 248_956_422}) == "human"
    assert infer_organism_from_genome("unknown", {"chr1": 248_956_422}) == "human"
    assert infer_organism_from_genome("unknown", {"chr1": 195_471_971}) == "mouse"


def test_browser_alphagenome_lifecycle_and_edits(tmp_path: Path) -> None:
    # Skip (not fail) in environments without the optional pymisha_nn adapter package.
    AlphaGenomeRunner = pytest.importorskip("pymisha_nn.alphagenome").AlphaGenomeRunner

    db_dir = _build_db(tmp_path / "db")
    meta_m = _write_meta(tmp_path / "track_metadata_mouse.tsv", "mouse")
    _write_meta(tmp_path / "track_metadata_human.tsv", "human")
    # Also drop a dummy .safetensors to verify directory discovery.
    wdir = tmp_path / "weights"
    wdir.mkdir()
    (wdir / "model_all_folds.safetensors").write_bytes(b"dummy")

    runner = AlphaGenomeRunner(
        _MiniAlphaGenome(),
        organism="mouse",
        in_window=4096,
        out_span=2048,
        resolution=1,
        metadata_path=meta_m,
        device="cpu",
        amp_dtype=None,
    )
    app = create_app(
        db_path=db_dir,
        initial_models={"ag_mouse": runner},
        models_root=tmp_path,
    )

    async def run() -> None:
        # 1) Capabilities & model serialization
        st, info = await _req(app, "GET", "/api/models")
        assert st == 200
        assert info["ml"]["default_alphagenome_organism"] == "mouse"
        assert len(info["models"]) == 1
        m = info["models"][0]
        assert m["adapter"] == "alphagenome"
        assert m["organism"] == "mouse"
        assert m["resolution"] == 1
        assert m["seq_len"] == 4096
        assert m["out_span"] == 2048
        assert "dnase:mean" in m["recommended_heads"]
        head_by_name = {h["name"]: h for h in m["heads"]}
        assert "ES-E14" in head_by_name["dnase:0"]["label"]
        assert "ctcf" in head_by_name["chip_tf:0"]["search"]

        # 2) Directory discovery finds .safetensors
        st, disc = await _req(app, "POST", "/api/models/discover", body_json={"path": str(wdir)})
        assert st == 200
        assert len(disc["alphagenome_weights"]) == 1
        assert disc["alphagenome_weights"][0]["name"] == "model_all_folds"

        # 3) Query dnase:mean, then add chip_tf:0 & dnase:0 at same locus -> embedding cache hits!
        st, q1 = await _req(
            app,
            "POST",
            "/api/signals",
            body_json={
                "chrom": "chr1",
                "start": 7168,
                "end": 9216,
                "tracks": [{"id": "t1", "kind": "model", "model_alias": "ag_mouse", "head": "dnase:mean", "binsize": 128}],
            },
        )
        assert st == 200
        t1 = q1["tracks"][0]
        assert "error" not in t1
        fwd_after_1 = q1["model_stats"]["ag_mouse"]["n_forward_passes"]
        assert fwd_after_1 >= 1

        st, q2 = await _req(
            app,
            "POST",
            "/api/signals",
            body_json={
                "chrom": "chr1",
                "start": 7168,
                "end": 9216,
                "tracks": [
                    {"id": "t2", "kind": "model", "model_alias": "ag_mouse", "head": "dnase:0", "binsize": 128},
                    {"id": "t3", "kind": "model", "model_alias": "ag_mouse", "head": "chip_tf:0", "binsize": 128},
                ],
            },
        )
        assert st == 200
        assert q2["model_stats"]["ag_mouse"]["n_forward_passes"] == fwd_after_1
        assert q2["model_stats"]["ag_mouse"]["n_emb_cache_hits"] >= 1

        # 4) In-silico edit produces measurable delta on AlphaGenome track!
        st, ed_res = await _req(
            app,
            "POST",
            "/api/edits",
            body_json={
                "name": "implant_A",
                "anchor": "center",
                "ops": [{"op": "implant", "chrom": "chr1", "start": 7424, "end": 7680, "seq": "A" * 256}],
            },
        )
        assert st == 200
        eid = ed_res["edit"]["id"]
        st, q_ed = await _req(
            app,
            "POST",
            "/api/signals",
            body_json={
                "chrom": "chr1",
                "start": 7424,
                "end": 7680,
                "tracks": [
                    {"id": "wt", "kind": "model", "model_alias": "ag_mouse", "head": "dnase:0", "binsize": 128},
                    {"id": "ed", "kind": "model", "model_alias": "ag_mouse", "head": "dnase:0", "edit_id": eid, "binsize": 128},
                ],
            },
        )
        assert st == 200
        wt_vals = np.asarray(q_ed["tracks"][0]["values"], dtype=float)
        ed_vals = np.asarray(q_ed["tracks"][1]["values"], dtype=float)
        assert float(np.nanmean(ed_vals - wt_vals)) > 0.5

        # 5) Live PATCH: switch resolution 1 -> 128 (must fail while splice_sites vtrack is bound)
        st, _ = await _req(app, "POST", "/api/models/ag_mouse/vtracks", body_json={"head": "splice_sites:0"})
        assert st == 200
        st, err_r = await _req(app, "PATCH", "/api/models/ag_mouse", body_json={"resolution": 128})
        assert st == 400
        assert "resolution=1" in err_r["detail"]

        # Remove splice vtrack, switch resolution to 128 bp & window to 2048 bp -> succeeds!
        st, _ = await _req(app, "DELETE", "/api/vtracks/ag_mouse_splice_sites_0")
        assert st == 200
        st, upd = await _req(app, "PATCH", "/api/models/ag_mouse", body_json={"resolution": 128, "in_window": 2048})
        assert st == 200
        assert upd["model"]["resolution"] == 128
        assert upd["model"]["bin_size"] == 128
        assert upd["model"]["seq_len"] == 2048
        sp_head = next(h for h in upd["model"]["heads"] if h["name"] == "splice_sites:0")
        assert sp_head["disabled_reason"] is not None

        # 6) Per-model max_windows cap blocks oversized viewports cleanly
        st, _ = await _req(app, "PATCH", "/api/models/ag_mouse", body_json={"max_windows": 1})
        assert st == 200
        st, z_res = await _req(
            app,
            "POST",
            "/api/signals",
            body_json={
                "chrom": "chr1",
                "start": 0,
                "end": 16000,
                "tracks": [{"id": "big", "kind": "model", "model_alias": "ag_mouse", "head": "dnase:mean", "binsize": 128}],
            },
        )
        assert st == 200
        assert z_res["tracks"][0]["zoom_required"] is True
        assert z_res["tracks"][0]["max_windows"] == 1

        # 7) Live organism switch clears old organism vtracks
        st, _ = await _req(app, "POST", "/api/models/ag_mouse/vtracks", body_json={"head": "dnase:0"})
        assert st == 200
        st, sw = await _req(app, "PATCH", "/api/models/ag_mouse", body_json={"organism": "human"})
        assert st == 200
        assert sw["model"]["organism"] == "human"
        assert all(v["model_alias"] != "ag_mouse" for v in sw["model_vtracks"])

        # 8) Clear cache empties embedding cache too
        st, clr = await _req(app, "POST", "/api/models/cache/clear", body_json={"reset_stats": True})
        assert st == 200
        assert clr["cleared"] is True

    asyncio.run(run())
