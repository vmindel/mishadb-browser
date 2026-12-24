"""Model-predicted 2D V-plots: tiled prediction, caching and ref/alt/delta queries."""

from __future__ import annotations

from typing import Any

import numpy as np

from .engine_common import StaleRequestError, _EditSig, _VPlotKey, _safe_scalar, _span_label
from .models import (
    DEFAULT_MAX_2D_WINDOWS,
    MAX_2D_POS_BINS,
    estimate_model_windows,
    extract_window_ohe_batch,
    max_span_for_windows,
    resample_2d_vplot_grid,
    run_predict_2d_vplot,
)


def _positive_grid_stats(grid: np.ndarray) -> dict[str, float]:
    """Colour-scale statistics of a non-negative predicted density."""
    nz = grid[grid > 1e-12]
    p98 = _safe_scalar(np.percentile(nz, 98), 1e-6) if len(nz) else 1e-6
    p99 = _safe_scalar(np.percentile(nz, 99), 1e-6) if len(nz) else 1e-6
    max_val = _safe_scalar(grid.max(), 0.0) if grid.size else 0.0
    total_sig = _safe_scalar(grid.sum(), 0.0)
    return {
        "max_val": max_val,
        "p98": max(1e-9, p98),
        "p99": max(1e-9, p99),
        "total_signal": total_sig,
    }


class VPlotMixin:
    """Model-predicted 2D V-plots. Mixed into MishaEngine."""

    # ------------------------------------------------------------------
    # Predicted 2D Fragment / V-Plot Queries (CutHeadV4.predict_2d_vplot)
    # ------------------------------------------------------------------

    def _tile_predict_2d_locked(
        self,
        rec: dict[str, Any],
        chrom: str,
        start: int,
        end: int,
        *,
        bias_free: bool,
        scale: str,
        want_midpoints: bool,
        edit_id: str | None,
        view_token: tuple[str, int] | None = None,
    ) -> tuple[np.ndarray, np.ndarray, np.ndarray | None]:
        """Tile, cache, and stitch 2D fragment predictions across [start, end) at 1 bp X resolution.

        Caller holds self._lock exactly once; it is released while the model runs.
        """
        alias = rec["alias"]
        seq_len = int(rec["seq_len"])
        out_w = int(rec["out_window"])
        bin_size = int(rec["bin_size"])
        out_span = int(rec["out_span"])
        stride = int(rec["stride"])
        flank = max(0, (seq_len - out_span) // 2)
        chrom_len = self.chrom_sizes[chrom]
        cond = int(rec.get("cond", 0))
        rc_avg = bool(rec.get("rc_average", True))

        edit_rec = self._seq_edits.get(edit_id) if edit_id else None
        literal_ops = edit_rec["_literal_ops"] if edit_rec is not None else None
        anchor = edit_rec["anchor"] if edit_rec is not None else "center"
        chrom_ops = (
            [op for op in literal_ops if op[0] == chrom]
            if literal_ops is not None
            else None
        )
        edit_sig = (
            (edit_id, anchor, tuple(chrom_ops))
            if (edit_rec is not None and chrom_ops)
            else None
        )

        t0 = max(0, ((start - out_span + stride) // stride) * stride)
        tile_out_starts: list[int] = []
        pos = t0
        while pos < end:
            tile_out_starts.append(pos)
            pos += stride
        if not tile_out_starts:
            tile_out_starts = [t0]

        runner_cache_key = getattr(rec["runner"], "cache_key", None)
        use_cache = runner_cache_key is not None
        runner_uid = rec.get("_runner_uid")

        def tile_key(os_bp: int) -> _VPlotKey:
            return _VPlotKey(
                alias=alias,
                runner_uid=runner_uid,
                runner_cache_key=runner_cache_key,
                cond=cond,
                rc_average=rc_avg,
                bias_free=bool(bias_free),
                scale=str(scale),
                chrom=chrom,
                edit_sig=_EditSig(*edit_sig) if edit_sig is not None else None,
                tile_start=os_bp,
            )

        tile_map: dict[int, tuple[np.ndarray, np.ndarray, np.ndarray | None]] = {}

        def missing_tiles() -> list[int]:
            missing: list[int] = []
            for os_bp in tile_out_starts:
                if os_bp in tile_map:
                    continue
                cached = self._vplot_2d_cache.get(tile_key(os_bp)) if use_cache else None
                if cached is None or (want_midpoints and cached[2] is None):
                    missing.append(os_bp)
                else:
                    tile_map[os_bp] = cached
            return missing

        if missing_tiles():
            token = self._inference_token_locked(rec, edit_id)
            with self._unlocked_inference():
                with self._lock:
                    self.check_view(view_token)
                    self._check_inference_current_locked(token, rec, edit_id)
                    missing_starts = missing_tiles()  # another request may have filled some
                    if missing_starts:
                        x_ohe = extract_window_ohe_batch(
                            chrom,
                            [os_bp - flank for os_bp in missing_starts],
                            seq_len,
                            chrom_len,
                            literal_ops=literal_ops,
                            anchor=anchor,
                            chrom_names=list(self.chrom_sizes),
                        )
                if missing_starts:
                    pred_L, pred_R, pred_M = run_predict_2d_vplot(
                        rec,
                        x_ohe,
                        bias_free=bias_free,
                        scale=scale,
                        include_midpoints=want_midpoints,
                    )
                    for idx, os_bp in enumerate(missing_starts):
                        l_tile = np.array(pred_L[idx], dtype=np.float32, copy=True, order="C")
                        r_tile = np.array(pred_R[idx], dtype=np.float32, copy=True, order="C")
                        m_tile = (
                            np.array(pred_M[idx], dtype=np.float32, copy=True, order="C")
                            if pred_M is not None
                            else None
                        )
                        tile_map[os_bp] = (l_tile, r_tile, m_tile)
                    with self._lock:
                        self._check_inference_current_locked(token, rec, edit_id)
                        for os_bp in missing_starts if use_cache else ():
                            l_tile, r_tile, m_tile = tile_map[os_bp]
                            ck = tile_key(os_bp)
                            old = self._vplot_2d_cache.pop(ck, None)
                            if old is not None:
                                self._vplot_2d_cache_bytes -= old[0].nbytes + old[1].nbytes + (old[2].nbytes if old[2] is not None else 0)
                            self._vplot_2d_cache[ck] = (l_tile, r_tile, m_tile)
                            self._vplot_2d_cache_bytes += l_tile.nbytes + r_tile.nbytes + (m_tile.nbytes if m_tile is not None else 0)
                            while self._vplot_2d_cache_bytes > self._vplot_2d_cache_max_bytes and len(self._vplot_2d_cache) > 1:
                                _, ev = self._vplot_2d_cache.popitem(last=False)
                                self._vplot_2d_cache_bytes -= ev[0].nbytes + ev[1].nbytes + (ev[2].nbytes if ev[2] is not None else 0)

        first_tile = tile_map[tile_out_starts[0]]
        n_mlen = int(first_tile[0].shape[0])
        span = max(1, end - start)
        acc_L = np.zeros((n_mlen, span), dtype=np.float32)
        acc_R = np.zeros((n_mlen, span), dtype=np.float32)
        acc_M = np.zeros((n_mlen, span), dtype=np.float32) if want_midpoints else None
        has_mid = False
        weight = np.zeros((1, span), dtype=np.float32)

        for os_bp in tile_out_starts:
            l_tile, r_tile, m_tile = tile_map[os_bp]
            if use_cache:
                ck = tile_key(os_bp)
                if ck in self._vplot_2d_cache:
                    self._vplot_2d_cache.move_to_end(ck)
            # Tile covers [os_bp, os_bp + out_span); expand bin_size > 1 per-bp density
            if bin_size > 1 and l_tile.shape[1] == out_w:
                inv_bs = np.float32(1.0 / float(bin_size))
                l_bp = np.repeat(l_tile * inv_bs, bin_size, axis=1)
                r_bp = np.repeat(r_tile * inv_bs, bin_size, axis=1)
                m_bp = (
                    np.repeat(m_tile * inv_bs, bin_size, axis=1)
                    if (m_tile is not None and acc_M is not None)
                    else None
                )
            else:
                l_bp, r_bp, m_bp = l_tile, r_tile, m_tile
            tile_end = os_bp + l_bp.shape[1]
            ov_s = max(start, os_bp)
            ov_e = min(end, tile_end)
            if ov_e <= ov_s:
                continue
            dst_sl = slice(ov_s - start, ov_e - start)
            src_sl = slice(ov_s - os_bp, ov_e - os_bp)
            acc_L[:, dst_sl] += l_bp[:, src_sl]
            acc_R[:, dst_sl] += r_bp[:, src_sl]
            if acc_M is not None and m_bp is not None:
                acc_M[:, dst_sl] += m_bp[:, src_sl]
                has_mid = True
            weight[:, dst_sl] += 1.0

        inv_w = np.where(weight > 0, 1.0 / np.maximum(weight, 1.0), 0.0).astype(np.float32)
        acc_L *= inv_w
        acc_R *= inv_w
        if acc_M is not None and has_mid:
            acc_M *= inv_w
            return acc_L, acc_R, acc_M
        return acc_L, acc_R, None

    def query_model_2d(
        self,
        chrom: str,
        start: int,
        end: int,
        tracks: list[dict[str, Any]],
        width_px: int = 1000,
        view_token: tuple[str, int] | None = None,
    ) -> dict[str, Any]:
        """Run live predicted 2D fragment / V-plot queries for CutHeadV4 & 2D-capable models."""
        self.check_view(view_token)
        out_tracks: list[dict[str, Any]] = []
        with self._lock:
            self.check_view(view_token)
            chrom, start, end = self.clamp_region(chrom, start, end)
            catalog_version = self._catalog_version  # self._lock is released during inference
            span = max(1, end - start)
            eff_pos_bins = max(80, min(MAX_2D_POS_BINS, min(span, max(240, int(width_px or 1000)))))
            if span <= MAX_2D_POS_BINS:
                eff_pos_bins = span
            for spec in tracks:
                self.check_view(view_token)
                self._check_catalog_current_locked(catalog_version)
                tid = str(spec.get("id") or "")
                alias = str(spec.get("model_alias") or "").strip()
                rec = self._models.get(alias)
                if rec is None:
                    out_tracks.append({"id": tid, "model_alias": alias, "error": f"Model '{alias}' is not loaded."})
                    continue
                if not rec.get("supports_2d"):
                    out_tracks.append({"id": tid, "model_alias": alias, "error": f"Model '{alias}' does not support 2D fragment predictions."})
                    continue

                edit_id = spec.get("edit_id")
                edit_id = str(edit_id).strip() if edit_id else None
                if edit_id is not None and edit_id not in self._seq_edits:
                    out_tracks.append({"id": tid, "model_alias": alias, "error": f"Sequence edit '{edit_id}' is not defined."})
                    continue

                diff_mode = bool(spec.get("diff_mode", False)) and (edit_id is not None)
                feat = str(spec.get("feature") or "cuts").lower()
                if feat not in ("cuts", "cuts_left", "cuts_right", "midpoint"):
                    feat = "cuts"
                bias_free = bool(spec.get("bias_free", False))
                scale = "prob" if str(spec.get("scale") or "expected").lower() == "prob" else "expected"

                model_lmin = int(rec.get("vplot_len_min", 40))
                model_lstep = int(rec.get("vplot_len_step", 4))
                model_lmax = int(rec.get("vplot_len_max", 296))
                try:
                    lo_len = max(1, int(spec.get("min_len") if spec.get("min_len") is not None else 20))
                    hi_len = max(lo_len + model_lstep, min(5000, int(spec.get("max_len") if spec.get("max_len") is not None else 300)))
                except (TypeError, ValueError, OverflowError) as exc:
                    out_tracks.append({"id": tid, "model_alias": alias, "error": f"Invalid min_len/max_len: {exc}"})
                    continue
                len_bins = max(16, min(120, int(round((hi_len - lo_len) / float(max(1, model_lstep))))))

                eff_max = self._effective_model_window_cap_locked(rec)
                cap_2d = max(1, min(eff_max, max(DEFAULT_MAX_2D_WINDOWS, eff_max // 4)))
                n_win = estimate_model_windows(span, int(rec["out_span"]), int(rec["stride"]))
                needed = n_win * (2 if diff_mode else 1)
                if needed > cap_2d:
                    eff_cap = max(1, cap_2d // (2 if diff_mode else 1))
                    max_span = max_span_for_windows(eff_cap, int(rec["out_span"]), int(rec["stride"]))
                    out_tracks.append(
                        {
                            "id": tid,
                            "model_alias": alias,
                            "mode": "zoom_in",
                            "zoom_required": True,
                            "needed_windows": int(needed),
                            "max_windows": int(cap_2d),
                            "max_span": int(max_span),
                            "message": (
                                f"Zoom in to ≤ {_span_label(max_span)} for predicted 2D V-plot '{alias}' "
                                f"({needed:,} > {cap_2d:,} 2D window limit)"
                            ),
                        }
                    )
                    continue

                try:
                    edit_warning: str | None = None
                    if edit_id is not None and self._edit_shifts_coordinates_locked(edit_id, chrom):
                        edit_warning = (
                            "Length-changing edit shifts coordinates relative to anchor; "
                            "overlapping tiles / Δ2D pixels may be offset."
                        )

                    want_mid = feat == "midpoint"
                    spec_token = self._inference_token_locked(rec, edit_id)
                    L_main, R_main, M_main = self._tile_predict_2d_locked(
                        rec,
                        chrom,
                        start,
                        end,
                        bias_free=bias_free,
                        scale=scale,
                        want_midpoints=want_mid,
                        edit_id=edit_id,
                        view_token=view_token,
                    )

                    def _rs(arr: np.ndarray) -> np.ndarray:
                        return resample_2d_vplot_grid(
                            arr,
                            model_len_min=model_lmin,
                            model_len_step=model_lstep,
                            min_len=lo_len,
                            max_len=hi_len,
                            pos_bins=eff_pos_bins,
                            len_bins=len_bins,
                        )

                    ndigits = 8 if scale == "prob" else 6

                    def density_head(mode: str, grid: np.ndarray) -> dict[str, Any]:
                        """Fields every predicted-density entry starts with."""
                        return {
                            "id": tid,
                            "model_alias": alias,
                            "mode": mode,
                            "is_continuous": True,
                            "predicted": True,
                            "feature": feat,
                            "bias_free": bias_free,
                            "scale": scale,
                            "edit_id": edit_id,
                            "min_len": lo_len,
                            "max_len": hi_len,
                            "model_len_min": model_lmin,
                            "model_len_max": model_lmax,
                            "pos_bins": int(grid.shape[1]),
                            "len_bins": int(grid.shape[0]),
                        }

                    if diff_mode:
                        self.check_view(view_token)
                        self._check_inference_current_locked(spec_token, rec, edit_id)
                        L_wt, R_wt, M_wt = self._tile_predict_2d_locked(
                            rec,
                            chrom,
                            start,
                            end,
                            bias_free=bias_free,
                            scale=scale,
                            want_midpoints=want_mid,
                            edit_id=None,
                            view_token=view_token,
                        )
                        # The edited half was predicted before the reference half: still valid?
                        self._check_inference_current_locked(spec_token, rec, edit_id)
                        if feat == "midpoint":
                            if M_main is None or M_wt is None:
                                out_tracks.append(
                                    {
                                        "id": tid,
                                        "model_alias": alias,
                                        "error": "Model does not provide midpoint 2D predictions.",
                                    }
                                )
                                continue
                            m1 = np.nan_to_num(M_main, nan=0.0, posinf=0.0, neginf=0.0)
                            m0 = np.nan_to_num(M_wt, nan=0.0, posinf=0.0, neginf=0.0)
                            dgrid = _rs(m1 - m0)
                        elif feat == "cuts_left":
                            l1 = np.nan_to_num(L_main, nan=0.0, posinf=0.0, neginf=0.0)
                            l0 = np.nan_to_num(L_wt, nan=0.0, posinf=0.0, neginf=0.0)
                            dgrid = _rs(l1 - l0)
                        elif feat == "cuts_right":
                            r1 = np.nan_to_num(R_main, nan=0.0, posinf=0.0, neginf=0.0)
                            r0 = np.nan_to_num(R_wt, nan=0.0, posinf=0.0, neginf=0.0)
                            dgrid = _rs(r1 - r0)
                        else:
                            l1 = np.nan_to_num(L_main, nan=0.0, posinf=0.0, neginf=0.0)
                            r1 = np.nan_to_num(R_main, nan=0.0, posinf=0.0, neginf=0.0)
                            l0 = np.nan_to_num(L_wt, nan=0.0, posinf=0.0, neginf=0.0)
                            r0 = np.nan_to_num(R_wt, nan=0.0, posinf=0.0, neginf=0.0)
                            dgrid = _rs((l1 + r1) - (l0 + r0))
                        dgrid = np.nan_to_num(dgrid, nan=0.0, posinf=0.0, neginf=0.0)
                        abs_vals = np.abs(dgrid)
                        nz = abs_vals[abs_vals > 1e-12]
                        abs_p99 = _safe_scalar(np.percentile(nz, 99), 1e-6) if len(nz) else 1e-6
                        max_abs = _safe_scalar(abs_vals.max(), 0.0) if abs_vals.size else 0.0
                        total_sig = _safe_scalar(dgrid.sum(), 0.0)
                        entry: dict[str, Any] = {
                            **density_head("density_diff", dgrid),
                            "diff_grid": np.round(dgrid, ndigits).ravel().tolist(),
                            "abs_p99": max(1e-9, abs_p99),
                            "max_abs": max_abs,
                            "total_signal": total_sig,
                        }
                    elif feat == "midpoint":
                        if M_main is None:
                            out_tracks.append(
                                {
                                    "id": tid,
                                    "model_alias": alias,
                                    "error": "Model does not provide midpoint 2D predictions.",
                                }
                            )
                            continue
                        gm = np.nan_to_num(_rs(M_main), nan=0.0, posinf=0.0, neginf=0.0)
                        stats = _positive_grid_stats(gm)
                        entry = {
                            **density_head("density", gm),
                            "grid": np.round(gm, ndigits).ravel().tolist(),
                            **stats,
                        }
                    else:
                        gl = (
                            np.nan_to_num(_rs(L_main), nan=0.0, posinf=0.0, neginf=0.0)
                            if feat in ("cuts", "cuts_left")
                            else None
                        )
                        gr = (
                            np.nan_to_num(_rs(R_main), nan=0.0, posinf=0.0, neginf=0.0)
                            if feat in ("cuts", "cuts_right")
                            else None
                        )
                        if gl is not None and gr is not None:
                            comb = gl + gr
                        elif gl is not None:
                            comb = gl
                        else:
                            comb = gr
                        ref_grid = gl if gl is not None else gr
                        stats = _positive_grid_stats(comb)
                        entry = {
                            **density_head("density", ref_grid),
                            "left_grid": np.round(gl, ndigits).ravel().tolist() if gl is not None else None,
                            "right_grid": np.round(gr, ndigits).ravel().tolist() if gr is not None else None,
                            **stats,
                        }
                    if edit_warning is not None:
                        entry["warning"] = edit_warning
                    out_tracks.append(entry)
                except StaleRequestError:
                    raise
                except Exception as exc:
                    out_tracks.append({"id": tid, "model_alias": alias, "error": str(exc)})

            self._check_catalog_current_locked(catalog_version)
            model_stats = self._model_stats_locked(emb_cache_hits=False)

        return {
            "chrom": chrom,
            "start": start,
            "end": end,
            "model_stats": model_stats,
            "tracks": out_tracks,
        }
