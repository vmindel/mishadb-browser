"""Hi-C contact maps predicted by models: binning, observed/expected, caching and queries."""

from __future__ import annotations

import math
from typing import Any

import numpy as np
import pymisha as pm

from .engine_common import StaleRequestError, _EditSig, _HicKey, _safe_scalar
from .models import extract_window_ohe_batch


MAX_HIC_BINS = 256
VALID_HIC_FUNCS = {"auto", "avg", "sum", "weighted.sum", "max", "min", "area"}
_NICE_HIC_BINS = (
    100,
    200,
    500,
    1_000,
    2_000,
    2_500,
    5_000,
    10_000,
    20_000,
    25_000,
    50_000,
    100_000,
    200_000,
    250_000,
    500_000,
    1_000_000,
    2_000_000,
    5_000_000,
)


class HicMixin:
    """Hi-C contact maps. Mixed into MishaEngine."""

    # ------------------------------------------------------------------
    # 2D Contact Maps (Native Misha 2D tracks + AlphaGenome contact_maps)
    # ------------------------------------------------------------------

    @staticmethod
    def _pick_auto_hic_bin(span: int, width_px: int) -> int:
        target_bins = max(60, min(180, int(max(300, width_px) // 6)))
        raw = max(1, math.ceil(span / float(target_bins)))
        for cand in _NICE_HIC_BINS:
            if cand >= raw:
                return cand
        return int(math.ceil(raw / 1_000_000.0) * 1_000_000)

    @staticmethod
    def _compute_hic_oe(mat: np.ndarray, *, treat_missing_as_zero: bool = False) -> np.ndarray:
        """Distance-normalize an upper-triangular (N, N) contact matrix (log2 O/E or centered).

        When ``treat_missing_as_zero`` is True (used for sparse non-negative ``points`` tracks),
        missing entries contribute 0 to the diagonal expected mean while remaining NaN in output.
        """
        n = int(mat.shape[0])
        out = np.full((n, n), np.nan, dtype=np.float64)
        finite_all = mat[np.isfinite(mat)]
        if finite_all.size == 0:
            return out
        has_neg = bool(np.min(finite_all) < 0.0)
        for d in range(n):
            diag = np.diagonal(mat, offset=d)
            fin = np.isfinite(diag)
            if not np.any(fin):
                continue
            vals = diag[fin]
            mean_d = (
                float(np.sum(vals)) / float(n - d)
                if (treat_missing_as_zero and not has_neg)
                else float(np.mean(vals))
            )
            idx_i = np.arange(n - d)
            idx_j = idx_i + d
            if has_neg:
                out[idx_i[fin], idx_j[fin]] = vals - mean_d
            elif mean_d > 1e-12:
                eps = max(1e-6, 0.05 * mean_d)
                out[idx_i[fin], idx_j[fin]] = np.log2((np.maximum(0.0, vals) + eps) / (mean_d + eps))
            else:
                out[idx_i[fin], idx_j[fin]] = 0.0
        return out

    @staticmethod
    def _pool2x_hic_matrix(mat: np.ndarray) -> np.ndarray:
        """2x2 NaN-aware average pooling of an (N, N) contact matrix."""
        n = int(mat.shape[0])
        pad = n % 2
        if pad:
            m2 = np.full((n + 1, n + 1), np.nan, dtype=np.float64)
            m2[:n, :n] = mat
        else:
            m2 = mat.astype(np.float64, copy=False)
        n2 = m2.shape[0] // 2
        blocks = m2.reshape(n2, 2, n2, 2)
        valid = np.isfinite(blocks)
        cnt = valid.sum(axis=(1, 3))
        acc = np.where(valid, blocks, 0.0).sum(axis=(1, 3))
        return np.where(cnt > 0, acc / np.maximum(cnt, 1), np.nan)

    @staticmethod
    def _pack_hic_upper_triangle(
        mat: np.ndarray,
        *,
        ndigits: int = 5,
    ) -> tuple[list[float | None], dict[str, Any]]:
        """Pack upper triangle (i <= j) into flat JSON-safe list + summary quantiles."""
        n = int(mat.shape[0])
        iu = np.triu_indices(n)
        tri = mat[iu].astype(np.float64, copy=False)
        finite_mask = np.isfinite(tri)
        finite = tri[finite_mask]
        rounded = np.where(finite_mask, np.round(tri, ndigits), np.nan)
        tri_list: list[float | None] = [
            None if not math.isfinite(v) else float(v) for v in rounded.tolist()
        ]
        if finite.size > 0:
            abs_f = np.abs(finite)
            nz_abs = abs_f[abs_f > 1e-12]
            stats = {
                "min": _safe_scalar(np.min(finite), 0.0),
                "max": _safe_scalar(np.max(finite), 0.0),
                "p95": _safe_scalar(np.percentile(finite, 95), 0.0),
                "p98": _safe_scalar(np.percentile(finite, 98), 0.0),
                "abs_p98": _safe_scalar(np.percentile(nz_abs, 98), 1e-6) if nz_abs.size else 1e-6,
                "max_abs": _safe_scalar(np.max(abs_f), 0.0),
                "count": int(finite.size),
            }
        else:
            stats = {
                "min": None,
                "max": None,
                "p95": None,
                "p98": None,
                "abs_p98": 1e-6,
                "max_abs": 0.0,
                "count": 0,
            }
        return tri_list, stats

    def _predict_hic_window_locked(
        self,
        rec: dict[str, Any],
        chrom: str,
        win_start: int,
        head: str,
        edit_id: str | None,
        view_token: tuple[str, int] | None = None,
    ) -> np.ndarray:
        """Compute or retrieve a cached (S_pair, S_pair) float32 predicted contact matrix.

        Caller holds self._lock exactly once; it is released while the model runs.
        """
        W = int(rec["seq_len"])
        rc_avg = bool(rec.get("rc_average", False))
        edit_rec = self._seq_edits.get(edit_id) if edit_id is not None else None
        edit_sig = (
            _EditSig(edit_id, edit_rec["anchor"], tuple(edit_rec["_literal_ops"]))
            if edit_rec is not None
            else None
        )
        key = _HicKey(
            alias=rec["alias"],
            runner_uid=int(rec.get("_runner_uid", 0)),
            chrom=chrom,
            win_start=int(win_start),
            window=W,
            head=head,
            rc_average=rc_avg,
            edit_sig=edit_sig,
        )
        cached = self._hic_cache.get(key)
        if cached is not None:
            self._hic_cache.move_to_end(key)
            return cached

        token = self._inference_token_locked(rec, edit_id)
        with self._unlocked_inference():
            with self._lock:
                self.check_view(view_token)
                self._check_inference_current_locked(token, rec, edit_id)
                cached = self._hic_cache.get(key)  # another request may have computed it
                if cached is not None:
                    return cached
                runner = rec["runner"]
                x_ohe = extract_window_ohe_batch(
                    chrom,
                    [int(win_start)],
                    W,
                    int(self.chrom_sizes[chrom]),
                    literal_ops=edit_rec["_literal_ops"] if edit_rec is not None else None,
                    anchor=edit_rec["anchor"] if edit_rec is not None else "center",
                    chrom_names=list(self.chrom_sizes),
                )
            preds = runner.predict_contact_maps(x_ohe, [head], rc_average=rc_avg)
            mat = np.asarray(preds[head][0], dtype=np.float32)
            mat = np.ascontiguousarray(0.5 * (mat + mat.T))

            with self._lock:
                self._check_inference_current_locked(token, rec, edit_id)
                nbytes = int(mat.nbytes)
                if nbytes <= self._hic_cache_max_bytes:
                    prev = self._hic_cache.pop(key, None)
                    if prev is not None:
                        self._hic_cache_bytes -= prev.nbytes
                    self._hic_cache[key] = mat
                    self._hic_cache.move_to_end(key)
                    self._hic_cache_bytes += nbytes
                    while self._hic_cache_bytes > self._hic_cache_max_bytes and len(self._hic_cache) > 1:
                        _, old = self._hic_cache.popitem(last=False)
                        self._hic_cache_bytes -= old.nbytes
                    self._hic_cache_bytes = max(0, self._hic_cache_bytes)
        return mat

    def _find_covering_hic_win_start_locked(
        self,
        rec: dict[str, Any],
        chrom: str,
        start: int,
        end: int,
        head: str,
        edit_id: str | None,
    ) -> int | None:
        """Return an already-cached window start covering [start, end) to avoid re-running the trunk."""
        alias = rec["alias"]
        uid = int(rec.get("_runner_uid", 0))
        W = int(rec["seq_len"])
        rc_avg = bool(rec.get("rc_average", False))
        edit_rec = self._seq_edits.get(edit_id) if edit_id is not None else None
        edit_sig = (
            _EditSig(edit_id, edit_rec["anchor"], tuple(edit_rec["_literal_ops"]))
            if edit_rec is not None
            else None
        )
        span = max(1, end - start)
        if span > W:
            return None
        chrom_len = int(self.chrom_sizes[chrom])
        margin = min(int(rec.get("hic_bin_size") or 2048) * 2, max(0, (W - span) // 4))
        req_s = max(0, start - margin)
        req_e = min(chrom_len, end + margin)
        for k in reversed(list(self._hic_cache.keys())):
            if (
                k.alias == alias
                and k.runner_uid == uid
                and k.chrom == chrom
                and k.window == W
                and k.head == head
                and k.rc_average == rc_avg
                and k.edit_sig == edit_sig
            ):
                ws = int(k.win_start)
                we = ws + W
                if ws <= req_s and we >= req_e:
                    return ws
        return None

    def query_hic(
        self,
        chrom: str,
        start: int,
        end: int,
        tracks: list[dict[str, Any]],
        width_px: int = 1000,
        view_token: tuple[str, int] | None = None,
    ) -> dict[str, Any]:
        """Query 2D Hi-C / Micro-C contact maps (native Misha 2D tracks & AlphaGenome contact_maps)."""
        self.check_view(view_token)
        out_tracks: list[dict[str, Any]] = []
        with self._lock:
            self.check_view(view_token)
            chrom, start, end = self.clamp_region(chrom, start, end)
            catalog_version = self._catalog_version  # self._lock is released during inference
            chrom_len = int(self.chrom_sizes[chrom])
            span = max(1, end - start)
            auto_bin = self._pick_auto_hic_bin(span, width_px)

            for spec in tracks:
                self.check_view(view_token)
                self._check_catalog_current_locked(catalog_version)
                tid = str(spec.get("id") or "")
                kind = str(spec.get("kind") or "misha_2d").strip().lower()

                if kind in ("misha_2d", "hic"):
                    track_name = str(spec.get("track") or "").strip()
                    if not track_name or not pm.gtrack_exists(track_name):
                        out_tracks.append({"id": tid, "error": f"2D track not found: {track_name}"})
                        continue
                    try:
                        tinfo = self._get_track_info_locked(track_name)
                        if int(tinfo.get("dimensions", 1)) != 2:
                            out_tracks.append({"id": tid, "error": f"Track '{track_name}' is not a 2D track."})
                            continue

                        raw_bs = spec.get("binsize", "auto")
                        min_safe_bin = max(1, math.ceil(span / float(MAX_HIC_BINS)))
                        if raw_bs in ("auto", None, ""):
                            req_bin = auto_bin
                            req_label: Any = "auto"
                        else:
                            req_bin = max(1, int(raw_bs))
                            req_label = req_bin
                        clamped = req_bin < min_safe_bin
                        eff_bin = min_safe_bin if clamped else req_bin

                        grid_start = (start // eff_bin) * eff_bin
                        grid_end = max(grid_start + 1, min(chrom_len, math.ceil(end / float(eff_bin)) * eff_bin))
                        n_bins = max(1, math.ceil((grid_end - grid_start) / float(eff_bin)))
                        while n_bins > MAX_HIC_BINS + 2:
                            eff_bin = max(eff_bin + 1, math.ceil((grid_end - grid_start) / float(MAX_HIC_BINS)))
                            clamped = True
                            grid_start = (start // eff_bin) * eff_bin
                            grid_end = max(grid_start + 1, min(chrom_len, math.ceil(end / float(eff_bin)) * eff_bin))
                            n_bins = max(1, math.ceil((grid_end - grid_start) / float(eff_bin)))

                        raw_func = str(spec.get("func") or "auto").strip().lower()
                        if raw_func not in VALID_HIC_FUNCS:
                            raw_func = "auto"
                        track_type_2d = str(tinfo.get("type") or "rectangles").lower()
                        if raw_func == "auto":
                            eff_func = "sum" if track_type_2d == "points" else "avg"
                        elif raw_func == "sum" and track_type_2d == "rectangles":
                            # Misha 2D rectangles tracks do not support bare 'sum'; weighted.sum is the exact 2D sum.
                            eff_func = "weighted.sum"
                        else:
                            eff_func = raw_func
                        norm_mode = str(spec.get("norm") or "none").strip().lower()
                        if norm_mode not in ("none", "oe"):
                            norm_mode = "none"

                        raw_max_dist = spec.get("max_dist")
                        band = None
                        if raw_max_dist is not None and raw_max_dist not in ("", "auto", "full"):
                            try:
                                md = int(raw_max_dist)
                                if md > 0 and md + 2 * eff_bin < (grid_end - grid_start):
                                    d_lim = md + 2 * eff_bin
                                    band = (-d_lim, d_lim)
                            except (TypeError, ValueError):
                                band = None

                        scope_2d = pm.gintervals_2d(chrom, grid_start, grid_end, chrom, grid_start, grid_end)
                        vt_nm: str | None = None
                        try:
                            if eff_func == "avg":
                                expr = track_name
                            else:
                                vt_nm = "_mb_hic_tmp"
                                pm.gvtrack_create(vt_nm, src=track_name, func=eff_func)
                                expr = vt_nm

                            df = pm.gextract(
                                expr,
                                intervals=scope_2d,
                                iterator=[eff_bin, eff_bin],
                                band=band,
                                colnames=["val"],
                            )
                        finally:
                            if vt_nm is not None:
                                try:
                                    pm.gvtrack_rm(vt_nm)
                                except Exception:
                                    pass

                        cnt = np.zeros((n_bins, n_bins), dtype=np.int32)
                        if eff_func == "max":
                            acc = np.full((n_bins, n_bins), -np.inf, dtype=np.float64)
                        elif eff_func == "min":
                            acc = np.full((n_bins, n_bins), np.inf, dtype=np.float64)
                        else:
                            acc = np.zeros((n_bins, n_bins), dtype=np.float64)
                        if df is not None and len(df) > 0:
                            s1 = df["start1"].to_numpy(dtype=np.int64, copy=False)
                            s2 = df["start2"].to_numpy(dtype=np.int64, copy=False)
                            vals = df["val"].to_numpy(dtype=np.float64, copy=False)
                            fin = np.isfinite(vals)
                            if np.any(fin):
                                bi = (s1[fin] - grid_start) // eff_bin
                                bj = (s2[fin] - grid_start) // eff_bin
                                inb = (bi >= 0) & (bi < n_bins) & (bj >= 0) & (bj < n_bins)
                                if np.any(inb):
                                    u = np.minimum(bi[inb], bj[inb])
                                    w_idx = np.maximum(bi[inb], bj[inb])
                                    v_inb = vals[fin][inb]
                                    if eff_func == "max":
                                        np.fmax.at(acc, (u, w_idx), v_inb)
                                    elif eff_func == "min":
                                        np.fmin.at(acc, (u, w_idx), v_inb)
                                    else:
                                        np.add.at(acc, (u, w_idx), v_inb)
                                    np.add.at(cnt, (u, w_idx), 1)

                        if eff_func in ("max", "min"):
                            mat = np.where(cnt > 0, acc, np.nan)
                        else:
                            mat = np.where(cnt > 0, acc / np.maximum(cnt, 1), np.nan)
                        if norm_mode == "oe":
                            mat = self._compute_hic_oe(
                                mat,
                                treat_missing_as_zero=(
                                    track_type_2d == "points"
                                    or eff_func in ("sum", "weighted.sum", "area")
                                ),
                            )

                        tri_list, stats = self._pack_hic_upper_triangle(mat)
                        out_tracks.append(
                            {
                                "id": tid,
                                "kind": "hic",
                                "track": track_name,
                                "track_type": tinfo.get("type"),
                                "predicted": False,
                                "is_diff": False,
                                "is_symmetric_norm": norm_mode == "oe",
                                "norm": norm_mode,
                                "func": eff_func,
                                "requested_binsize": req_label,
                                "effective_binsize": int(eff_bin),
                                "clamped": bool(clamped),
                                "n_bins": int(n_bins),
                                "bin_size": int(eff_bin),
                                "grid_start": int(grid_start),
                                "grid_end": int(max(grid_start, min(chrom_len, grid_start + n_bins * eff_bin))),
                                "tri_values": tri_list,
                                **stats,
                            }
                        )
                    except StaleRequestError:
                        raise
                    except Exception as exc:
                        out_tracks.append({"id": tid, "error": str(exc)})

                elif kind == "model_hic":
                    alias = str(spec.get("model_alias") or "").strip()
                    head = str(spec.get("head") or "contact_maps:0").strip()
                    rec = self._models.get(alias)
                    if rec is None:
                        out_tracks.append({"id": tid, "model_alias": alias, "error": f"Model '{alias}' is not loaded."})
                        continue
                    runner = rec["runner"]
                    if not rec.get("supports_hic") or not callable(getattr(runner, "predict_contact_maps", None)):
                        out_tracks.append(
                            {"id": tid, "model_alias": alias, "error": f"Model '{alias}' does not support 2D Hi-C contact maps."}
                        )
                        continue
                    edit_id = spec.get("edit_id")
                    edit_id = str(edit_id).strip() if edit_id else None
                    if edit_id is not None and edit_id not in self._seq_edits:
                        out_tracks.append({"id": tid, "model_alias": alias, "error": f"Sequence edit '{edit_id}' is not defined."})
                        continue
                    diff_mode = bool(spec.get("diff_mode", False)) and (edit_id is not None)
                    try:
                        runner.validate_contact_map(head)
                        W = int(rec["seq_len"])
                        pair_bin = int(rec.get("hic_bin_size") or 2048)

                        # Reuse an already-cached covering window if available to keep pan/zoom 0 ms.
                        win_start = self._find_covering_hic_win_start_locked(
                            rec, chrom, start, end, head, edit_id
                        )
                        if win_start is None and diff_mode:
                            win_start = self._find_covering_hic_win_start_locked(
                                rec, chrom, start, end, head, None
                            )
                        if win_start is None:
                            mid = (start + end) // 2
                            if chrom_len >= W:
                                raw_ws = max(0, min(chrom_len - W, mid - (W // 2)))
                                aligned_ws = (raw_ws // pair_bin) * pair_bin
                                tail_aligned_end = ((chrom_len - W) // pair_bin) * pair_bin + W
                                if end - start <= W and aligned_ws + W < end:
                                    ceil_ws = min(chrom_len - W, ((raw_ws + pair_bin - 1) // pair_bin) * pair_bin)
                                    if ceil_ws <= start and ceil_ws + W >= end:
                                        win_start = ceil_ws
                                    else:
                                        win_start = raw_ws
                                elif end > tail_aligned_end:
                                    win_start = chrom_len - W
                                else:
                                    win_start = aligned_ws
                            else:
                                win_start = ((chrom_len - W) // 2 // pair_bin) * pair_bin
                                if win_start + W < chrom_len:
                                    win_start = 0

                        edit_warning: str | None = None
                        if edit_id is not None and self._edit_shifts_coordinates_locked(edit_id, chrom):
                            edit_warning = (
                                "Length-changing edit shifts coordinates relative to anchor; "
                                "Δ Hi-C bins near the edit may be offset."
                            )

                        spec_token = self._inference_token_locked(rec, edit_id)
                        mat_main = self._predict_hic_window_locked(
                            rec, chrom, win_start, head, edit_id, view_token
                        )
                        if diff_mode:
                            self.check_view(view_token)
                            self._check_inference_current_locked(spec_token, rec, edit_id)
                            mat_wt = self._predict_hic_window_locked(
                                rec, chrom, win_start, head, None, view_token
                            )
                            # The edited map was predicted before the reference one: still valid?
                            self._check_inference_current_locked(spec_token, rec, edit_id)
                            mat_full = mat_main.astype(np.float64) - mat_wt.astype(np.float64)
                        else:
                            mat_full = mat_main.astype(np.float64)

                        s_pair = int(mat_full.shape[0])
                        win_end = win_start + s_pair * pair_bin
                        vis_s = max(0, win_start, start - 2 * pair_bin)
                        vis_e = min(chrom_len, win_end, end + 2 * pair_bin)
                        if s_pair == 0 or vis_s >= vis_e:
                            sub = np.empty((0, 0), dtype=np.float64)
                            grid_start = int(max(0, min(chrom_len, vis_s)))
                            eff_bin = pair_bin
                        else:
                            b0 = max(0, min(s_pair - 1, (vis_s - win_start) // pair_bin))
                            b1 = min(s_pair, max(b0 + 1, math.ceil((vis_e - win_start) / float(pair_bin))))
                            sub = mat_full[b0:b1, b0:b1]
                            grid_start = win_start + b0 * pair_bin
                            eff_bin = pair_bin
                            while sub.shape[0] > MAX_HIC_BINS:
                                sub = self._pool2x_hic_matrix(sub)
                                eff_bin *= 2

                        tri_list, stats = self._pack_hic_upper_triangle(sub)
                        entry: dict[str, Any] = {
                            "id": tid,
                            "kind": "model_hic",
                            "model_alias": alias,
                            "head": head,
                            "edit_id": edit_id,
                            "predicted": True,
                            "is_diff": bool(diff_mode),
                            "is_symmetric_norm": bool(diff_mode),
                            "native_bin_size": int(pair_bin),
                            "effective_binsize": int(eff_bin),
                            "n_bins": int(sub.shape[0]),
                            "bin_size": int(eff_bin),
                            "grid_start": int(grid_start),
                            "grid_end": int(max(grid_start, min(chrom_len, grid_start + sub.shape[0] * eff_bin))),
                            "window_start": int(win_start),
                            "window_end": int(win_end),
                            "window_span": int(W),
                            "tri_values": tri_list,
                            **stats,
                        }
                        if edit_warning is not None:
                            entry["warning"] = edit_warning
                        out_tracks.append(entry)
                    except StaleRequestError:
                        raise
                    except Exception as exc:
                        out_tracks.append({"id": tid, "model_alias": alias, "error": str(exc)})
                else:
                    out_tracks.append({"id": tid, "error": f"Unsupported Hi-C track kind: {kind}"})

            self._check_catalog_current_locked(catalog_version)
            model_stats = self._model_stats_locked()

        return {
            "chrom": chrom,
            "start": start,
            "end": end,
            "auto_binsize": auto_bin,
            "model_stats": model_stats,
            "tracks": out_tracks,
        }
