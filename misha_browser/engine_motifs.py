"""Reference sequence, PSSM library and motif hit scanning."""

from __future__ import annotations

import math
import re
from typing import Any

import numpy as np
import pymisha as pm

from .engine_common import _normalize_strand_mode
from .pssm import (
    calibrate_pssm,
    iupac_to_pssm,
    make_pssm_record,
    parse_motif_file_text,
    serialize_pssm,
)


MAX_SEQUENCE_SPAN = 50_000
MAX_PSSM_HITS_SPAN = 250_000
MAX_PSSM_HITS_RETURNED = 1_500
_COMPLEMENT = str.maketrans("ACGT", "TGCA")


class MotifsMixin:
    """Reference sequence, PSSMs and motif hits. Mixed into MishaEngine."""

    # ------------------------------------------------------------------
    # Reference DNA sequence
    # ------------------------------------------------------------------

    def query_sequence(
        self, chrom: str, start: int, end: int, view_token: tuple[str, int] | None = None
    ) -> dict[str, Any]:
        self.check_view(view_token)
        with self._lock:
            self.check_view(view_token)
            chrom, start, end = self.clamp_region(chrom, start, end)
            span = end - start
            if span > MAX_SEQUENCE_SPAN:
                return {
                    "chrom": chrom,
                    "start": start,
                    "end": end,
                    "sequence": None,
                    "too_wide": True,
                    "max_span": MAX_SEQUENCE_SPAN,
                }
            iv = pm.gintervals(chrom, start, end)
            seq_list = pm.gseq_extract(iv)
            seq = str(seq_list[0]) if seq_list else ""
        return {
            "chrom": chrom,
            "start": start,
            "end": end,
            "sequence": seq,
            "too_wide": False,
        }

    # ------------------------------------------------------------------
    # PSSM / PWM motif library & strand-resolved scanning
    # ------------------------------------------------------------------

    def list_pssms(self) -> list[dict[str, Any]]:
        with self._lock:
            return [serialize_pssm(p) for p in self._pssms.values()]

    def add_pssm(
        self,
        *,
        fmt: str,
        content: str,
        name: str | None = None,
        prior: float = 0.01,
    ) -> list[dict[str, Any]]:
        fmt_l = fmt.lower().strip()
        created: list[dict[str, Any]] = []
        with self._lock:
            if fmt_l == "iupac":
                df = iupac_to_pssm(content)
                motif_label = (name or content.strip().upper()).strip()
                parsed = {motif_label: df}
            else:
                parsed = parse_motif_file_text(content, fmt=fmt_l)

            for mid, df in parsed.items():
                label = name.strip() if (name and len(parsed) == 1) else mid
                base_id = re.sub(r"[^A-Za-z0-9_]+", "_", label).strip("_") or "motif"
                if base_id[0].isdigit():
                    base_id = f"m_{base_id}"
                pssm_id = base_id
                suffix = 2
                # Re-importing a custom motif replaces it; builtin / DB motifs are never overwritten.
                while pssm_id in self._pssms and self._pssms[pssm_id]["source"] != "custom":
                    pssm_id = f"{base_id}_{suffix}"
                    suffix += 1
                rec = make_pssm_record(
                    pssm_id=pssm_id,
                    name=label,
                    df=df,
                    source="custom",
                    prior=prior,
                )
                self._pssms[pssm_id] = rec
                created.append(serialize_pssm(rec))
        return created

    def delete_pssm(self, pssm_id: str) -> bool:
        with self._lock:
            rec = self._pssms.get(pssm_id)
            if rec is None:
                return False
            del self._pssms[pssm_id]
            return True

    def query_pssm_hits(
        self,
        pssm_id: str,
        chrom: str,
        start: int,
        end: int,
        rel_thresh: float = 0.82,
        prior: float | None = None,
        strand_mode: str = "both",
        view_token: tuple[str, int] | None = None,
    ) -> dict[str, Any]:
        self.check_view(view_token)
        strand_mode = _normalize_strand_mode(strand_mode)
        rel_thresh = float(rel_thresh)
        if not math.isfinite(rel_thresh):
            raise ValueError(f"rel_thresh must be finite, got {rel_thresh!r}.")
        rel_thresh = max(0.0, min(1.0, rel_thresh))

        with self._lock:
            self.check_view(view_token)
            chrom, start, end = self.clamp_region(chrom, start, end)
            span = end - start
            rec = self._pssms.get(pssm_id)
            if rec is None:
                raise ValueError(f"PSSM not found: {pssm_id}")
            pssm_df = rec["_df"]
            pssm_len = rec["length"]
            eff_prior = float(prior) if prior is not None else float(rec["prior"])
            if not (math.isfinite(eff_prior) and 0.0 < eff_prior < 0.5):
                raise ValueError(f"prior must be finite and in (0, 0.5), got {eff_prior!r}.")
            if abs(eff_prior - rec["prior"]) < 1e-9:
                min_sc, max_sc = rec["min_score"], rec["max_score"]
            else:
                min_sc, max_sc = calibrate_pssm(pssm_df, prior=eff_prior)

            score_range = max(1e-9, max_sc - min_sc)
            abs_thresh = min_sc + rel_thresh * score_range

            # When zoomed way out, switch to binned C++ pwm.count density (fast even across whole chrom)
            if span > MAX_PSSM_HITS_SPAN:
                nbins = 400
                binsize = max(20, math.ceil(span / nbins))
                vp = pm.gintervals(chrom, start, end)
                if strand_mode == "both":
                    # Sum separate +1 and -1 single-strand counts against the single-strand
                    # calibrated threshold so density counts match exact motif hits.
                    vt_fwd = "_mb_pssm_cnt_fwd"
                    vt_rev = "_mb_pssm_cnt_rev"
                    base_kw: dict[str, Any] = {
                        "func": "pwm.count",
                        "pssm": pssm_df,
                        "prior": eff_prior,
                        "score_thresh": abs_thresh,
                        "bidirect": False,
                    }
                    pm.gvtrack_create(vt_fwd, src=None, strand=1, **base_kw)
                    pm.gvtrack_create(vt_rev, src=None, strand=-1, **base_kw)
                    df = pm.gextract(
                        f"({vt_fwd}) + ({vt_rev})",
                        intervals=vp,
                        iterator=binsize,
                        colnames=["cnt"],
                    )
                else:
                    vt_name = "_mb_pssm_cnt"
                    vt_kwargs: dict[str, Any] = {
                        "func": "pwm.count",
                        "pssm": pssm_df,
                        "prior": eff_prior,
                        "score_thresh": abs_thresh,
                        "bidirect": False,
                        "strand": 1 if strand_mode == "fwd" else -1,
                    }
                    pm.gvtrack_create(vt_name, src=None, **vt_kwargs)
                    df = pm.gextract(vt_name, intervals=vp, iterator=binsize, colnames=["cnt"])
                def density_payload(
                    total: int, bin_starts: list[int], bin_ends: list[int], counts: list[int], max_count: int
                ) -> dict[str, Any]:
                    return {
                        "pssm_id": pssm_id,
                        "chrom": chrom,
                        "start": start,
                        "end": end,
                        "mode": "density",
                        "abs_thresh": round(abs_thresh, 3),
                        "rel_thresh": rel_thresh,
                        "min_score": round(min_sc, 3),
                        "max_score": round(max_sc, 3),
                        "total": total,
                        "bin_starts": bin_starts,
                        "bin_ends": bin_ends,
                        "counts": counts,
                        "max_count": max_count,
                    }

                if df is None or len(df) == 0:
                    return density_payload(0, [], [], [], 0)
                df = df.sort_values("start")
                counts = np.nan_to_num(df["cnt"].to_numpy(dtype=np.float64), nan=0.0).astype(int)
                return density_payload(
                    int(counts.sum()),
                    df["start"].astype(np.int64).tolist(),
                    df["end"].astype(np.int64).tolist(),
                    counts.tolist(),
                    int(counts.max()) if len(counts) else 0,
                )

            # Strand-resolved exact motif hits using gseq_pwm (obeying A20 & A21)
            chrom_len = self.chrom_sizes[chrom]
            ext_end = min(chrom_len, end + pssm_len - 1)
            seq_str = str(pm.gseq_extract(pm.gintervals(chrom, start, ext_end))[0])
            seq_upper = seq_str.upper()

            strands_to_scan = [1, -1] if strand_mode == "both" else ([1] if strand_mode == "fwd" else [-1])
            offset_chunks: list[np.ndarray] = []
            strand_chunks: list[np.ndarray] = []
            score_chunks: list[np.ndarray] = []

            for st in strands_to_scan:
                scores = np.asarray(
                    pm.gseq_pwm(
                        [seq_str],
                        pssm_df,
                        mode="scores",
                        prior=eff_prior,
                        bidirect=False,
                        strand=st,
                        extend=False,
                    )[0][:span],
                    dtype=np.float64,
                )
                valid_idx = np.nonzero(np.isfinite(scores) & (scores >= abs_thresh))[0]
                if len(valid_idx):
                    offset_chunks.append(valid_idx.astype(np.int64, copy=False))
                    strand_chunks.append(np.full(len(valid_idx), st, dtype=np.int8))
                    score_chunks.append(scores[valid_idx])

        if offset_chunks:
            all_offsets = np.concatenate(offset_chunks)
            all_strands = np.concatenate(strand_chunks)
            all_scores = np.concatenate(score_chunks)
        else:
            all_offsets = np.empty(0, dtype=np.int64)
            all_strands = np.empty(0, dtype=np.int8)
            all_scores = np.empty(0, dtype=np.float64)

        total = int(len(all_scores))
        truncated = False
        if total > MAX_PSSM_HITS_RETURNED:
            top_idx = np.argpartition(-all_scores, MAX_PSSM_HITS_RETURNED - 1)[:MAX_PSSM_HITS_RETURNED]
            all_offsets = all_offsets[top_idx]
            all_strands = all_strands[top_idx]
            all_scores = all_scores[top_idx]
            truncated = True

        if len(all_scores):
            order = np.lexsort((-all_scores, all_offsets))
            all_offsets = all_offsets[order]
            all_strands = all_strands[order]
            all_scores = all_scores[order]

        hits: list[dict[str, Any]] = []
        for offset, st, sc in zip(all_offsets.tolist(), all_strands.tolist(), all_scores.tolist()):
            rel = max(0.0, min(1.0, (sc - min_sc) / score_range))
            pos = start + offset
            seq = seq_upper[offset : offset + pssm_len]  # genomic (plus strand)
            hits.append(
                {
                    "start": pos,
                    "end": pos + pssm_len,
                    "strand": int(st),
                    "score": round(sc, 3),
                    "rel_score": round(rel, 3),
                    "seq": seq,
                    # As the motif reads it: reverse complement for minus-strand hits.
                    "match_seq": seq[::-1].translate(_COMPLEMENT) if st < 0 else seq,
                }
            )

        return {
            "pssm_id": pssm_id,
            "chrom": chrom,
            "start": start,
            "end": end,
            "mode": "hits",
            "abs_thresh": round(abs_thresh, 3),
            "rel_thresh": rel_thresh,
            "min_score": round(min_sc, 3),
            "max_score": round(max_sc, 3),
            "total": total,
            "truncated": truncated,
            "hits": hits,
        }
