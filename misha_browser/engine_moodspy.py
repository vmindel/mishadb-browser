"""External motif collections and ``moodspy`` region scanning as served by the engine.

Lock order: ``self._lock`` before ``self._moodspy_lock``. Never acquire ``self._lock``
while holding ``self._moodspy_lock``, and never hold ``self._lock`` during ``moodspy``
threshold DP or scanning.
"""

from __future__ import annotations

import re
from collections.abc import Sequence
from pathlib import Path
from typing import Any

import numpy as np
import pandas as pd
import pymisha as pm

from .moodspy_scan import (
    DEFAULT_MOODSPY_P_CUTOFF,
    MAX_MOODSPY_HITS,
    MAX_MOODSPY_P_CUTOFF,
    MAX_MOODSPY_SPAN,
    MIN_MOODSPY_P_CUTOFF,
    SUPPORTED_MOTIF_FORMATS,
    _motif_signature,
    discover_motif_files,
    import_moodspy,
    load_db_motif_collections,
    load_motif_collection_from_file,
    moodspy_available,
    parse_motif_collection_text,
    pssm_record_to_moodspy_motif,
    scan_sequence_with_moodspy,
    serialize_motif_collection,
    validate_motif_path,
)
from .pssm import BASES, make_pssm_record, serialize_pssm


class MoodspyMixin:
    """External motif collections and ``moodspy`` region scanning. Mixed into MishaEngine."""

    def get_moodspy_capabilities(self) -> dict[str, Any]:
        available, version = moodspy_available(self.moodspy_dir)
        return {
            "available": available,
            "version": version,
            "allow_runtime_load": bool(self.allow_runtime_motifs_load),
            "motifs_root": str(self.motifs_root) if self.motifs_root is not None else None,
            "max_span": MAX_MOODSPY_SPAN,
            "max_hits": MAX_MOODSPY_HITS,
            "default_p_cutoff": DEFAULT_MOODSPY_P_CUTOFF,
            "min_p_cutoff": MIN_MOODSPY_P_CUTOFF,
            "max_p_cutoff": MAX_MOODSPY_P_CUTOFF,
            "supported_formats": list(SUPPORTED_MOTIF_FORMATS),
        }

    def list_motif_collections(self) -> list[dict[str, Any]]:
        with self._moodspy_lock:
            return [serialize_motif_collection(r) for r in self._motif_collections.values()]

    def list_collection_motifs(
        self,
        collection_id: str,
        *,
        query: str | None = None,
        limit: int = 2000,
    ) -> dict[str, Any]:
        with self._moodspy_lock:
            rec = self._motif_collections.get(str(collection_id))
            if rec is None:
                raise KeyError(f"Motif collection not found: {collection_id}")
            meta = serialize_motif_collection(rec)
            summaries = list(rec["summaries"])

        q = query.strip().lower() if (query and str(query).strip()) else ""
        if q:
            filtered = [
                s
                for s in summaries
                if q in s["label"].lower()
                or q in s["name"].lower()
                or q in s["id"].lower()
                or q in s["consensus"].lower()
            ]
        else:
            filtered = summaries

        try:
            if isinstance(limit, bool):
                raise ValueError("limit must be an integer.")
            lim = max(1, min(20_000, int(limit)))
        except (TypeError, ValueError) as exc:
            raise ValueError(f"Invalid limit: {limit!r}") from exc

        total = len(filtered)
        return {
            "collection": meta,
            "query": query.strip() if q else "",
            "total": total,
            "truncated": total > lim,
            "motifs": [dict(s) for s in filtered[:lim]],
        }

    def discover_motif_files(self, raw_path: str | Path) -> dict[str, Any]:
        target = validate_motif_path(
            raw_path,
            allow_runtime_load=self.allow_runtime_motifs_load,
            motifs_root=self.motifs_root,
            check_policy=True,
        )
        return {
            "path": str(target),
            "files": discover_motif_files(
                target,
                allow_runtime_load=self.allow_runtime_motifs_load,
                motifs_root=self.motifs_root,
                check_policy=True,
            ),
        }

    def _store_collection_locked(self, rec: dict[str, Any]) -> dict[str, Any]:
        """Insert ``rec`` under a unique slugified id (idempotent reload for identical file path)."""
        base_id = rec["id"]
        if rec["source"] in ("file", "db") and rec["path"]:
            for existing_id, existing in self._motif_collections.items():
                if existing["source"] in ("file", "db") and existing["path"] == rec["path"]:
                    rec["id"] = existing_id
                    self._motif_collections[existing_id] = rec
                    return serialize_motif_collection(rec)

        cid = base_id
        suffix = 2
        while cid in self._motif_collections:
            cid = f"{base_id}_{suffix}"
            suffix += 1
        rec["id"] = cid
        self._motif_collections[cid] = rec
        return serialize_motif_collection(rec)

    def _refresh_db_motif_collections(
        self,
        db_path: str | Path,
        *,
        enforce_roots: bool = False,
    ) -> list[dict[str, Any]]:
        """Auto-load ``<GROOT>/motifs/`` collections off-lock and swap ``source == 'db'`` entries.

        Preserves CLI/runtime ``source == 'file'`` and browser ``source == 'upload'`` collections,
        and avoids duplicating any DB file whose canonical path is already loaded as ``'file'``.
        """
        target_db = Path(db_path).expanduser().resolve()
        allowed_roots: list[Path] | None = None
        if enforce_roots:
            roots: list[Path] = []
            if self.db_root is not None:
                roots.append(Path(self.db_root))
            if self.motifs_root is not None:
                roots.append(Path(self.motifs_root))
            if roots:
                allowed_roots = [target_db, *roots]
            elif not self.allow_runtime_motifs_load:
                allowed_roots = [target_db]

        # Parse motif files outside all locks so DB/viewport requests never stall.
        db_recs = load_db_motif_collections(
            target_db,
            allowed_roots=allowed_roots,
            moodspy_dir=self.moodspy_dir,
        )

        # Follow strict lock order (_lock -> _moodspy_lock) and guard against a concurrent DB switch.
        loaded: list[dict[str, Any]] = []
        with self._lock:
            if Path(self.db_path).expanduser().resolve() != target_db:
                return []
            with self._moodspy_lock:
                self._motif_collections = {
                    k: v for k, v in self._motif_collections.items() if v.get("source") != "db"
                }
                existing_file_paths = {
                    v["path"]
                    for v in self._motif_collections.values()
                    if v.get("source") == "file" and v.get("path")
                }
                for rec in db_recs:
                    if rec.get("path") and rec["path"] in existing_file_paths:
                        continue
                    loaded.append(self._store_collection_locked(rec))
        return loaded

    def load_motif_collection_file(
        self,
        raw_path: str | Path,
        *,
        alias: str | None = None,
        check_policy: bool = True,
    ) -> list[dict[str, Any]]:
        target = validate_motif_path(
            raw_path,
            allow_runtime_load=self.allow_runtime_motifs_load,
            motifs_root=self.motifs_root,
            check_policy=check_policy,
        )

        loaded: list[dict[str, Any]] = []
        if target.is_dir():
            files = discover_motif_files(
                target,
                allow_runtime_load=self.allow_runtime_motifs_load,
                motifs_root=self.motifs_root,
                check_policy=check_policy,
            )
            if not files:
                raise ValueError(f"No motif files found in {target}")
            for item in files:
                item_alias = alias if (alias and len(files) == 1) else item["alias"]
                rec = load_motif_collection_from_file(
                    Path(item["path"]),
                    alias=item_alias,
                    moodspy_dir=self.moodspy_dir,
                )
                with self._moodspy_lock:
                    loaded.append(self._store_collection_locked(rec))
            return loaded

        rec = load_motif_collection_from_file(
            target,
            alias=alias,
            moodspy_dir=self.moodspy_dir,
        )
        with self._moodspy_lock:
            loaded.append(self._store_collection_locked(rec))
        return loaded

    def import_motif_collection_text(
        self,
        *,
        content: str,
        name: str | None = None,
        filename: str | None = None,
        fmt: str | None = None,
    ) -> dict[str, Any]:
        # Client-supplied text does not read the server filesystem, so allow_runtime_motifs_load is not required.
        rec = parse_motif_collection_text(
            content,
            name=name,
            filename=filename,
            fmt=fmt,
            moodspy_dir=self.moodspy_dir,
        )
        with self._moodspy_lock:
            return self._store_collection_locked(rec)

    def delete_motif_collection(self, collection_id: str) -> bool:
        with self._moodspy_lock:
            return self._motif_collections.pop(str(collection_id), None) is not None

    def promote_collection_motif_to_pssm(self, collection_id: str, label: str) -> dict[str, Any]:
        with self._moodspy_lock:
            rec = self._motif_collections.get(str(collection_id))
            if rec is None:
                raise KeyError(f"Motif collection not found: {collection_id}")
            motif = rec["motif_by_label"].get(str(label))
            if motif is None:
                raise KeyError(f"Motif '{label}' not found in collection '{collection_id}'.")
            prob_mat = np.asarray(motif.probabilities(), dtype=np.float64).T
            display_name = str(getattr(motif, "name", "") or getattr(motif, "id", "") or label)

        df = pd.DataFrame(prob_mat, columns=list(BASES))
        base_id = re.sub(r"[^A-Za-z0-9_]+", "_", str(label)).strip("_") or "motif"
        if base_id[0].isdigit():
            base_id = f"m_{base_id}"

        with self._lock:
            pssm_id = base_id
            suffix = 2
            while pssm_id in self._pssms and self._pssms[pssm_id]["source"] != "custom":
                pssm_id = f"{base_id}_{suffix}"
                suffix += 1
            existing = self._pssms.get(pssm_id)
            if existing is not None and existing["source"] == "custom":
                return serialize_pssm(existing)
            pssm_rec = make_pssm_record(
                pssm_id=pssm_id,
                name=display_name,
                df=df,
                source="custom",
            )
            self._pssms[pssm_id] = pssm_rec
            return serialize_pssm(pssm_rec)

    def scan_region_moodspy(
        self,
        *,
        chrom: str,
        start: int,
        end: int,
        pssm_ids: list[str] | None = None,
        collection_id: str | None = None,
        motif_labels: list[str] | None = None,
        p_cutoff: float = DEFAULT_MOODSPY_P_CUTOFF,
        bg: str | Sequence[float] = "even",
        remove_overlaps: str = "opposite",
        strand_mode: str = "both",
        max_hits: int = 2000,
        view_token: tuple[str, int] | None = None,
    ) -> dict[str, Any]:
        self.check_view(view_token)

        try:
            if isinstance(start, bool) or isinstance(end, bool):
                raise ValueError("start and end must be integers.")
            s = int(start)
            e = int(end)
        except (TypeError, ValueError) as exc:
            raise ValueError(f"Invalid region coordinates: start={start!r}, end={end!r}") from exc

        pssm_snapshots: list[dict[str, Any]] = []
        with self._lock:
            self.check_view(view_token)
            resolved_chrom = self._resolve_chrom_locked(str(chrom))
            if resolved_chrom is None:
                raise ValueError(f"Unknown chromosome: {chrom}")
            chrom_len = int(self.chrom_sizes[resolved_chrom])
            if s < 0 or e <= s or e > chrom_len:
                raise ValueError(
                    f"Invalid region {resolved_chrom}:{s}-{e} (must satisfy 0 <= start < end <= {chrom_len})."
                )
            if e - s > MAX_MOODSPY_SPAN:
                raise ValueError(
                    f"Region span ({e - s:,} bp) exceeds moodspy max scan span ({MAX_MOODSPY_SPAN:,} bp)."
                )

            iv = pm.gintervals(resolved_chrom, s, e)
            seq_list = pm.gseq_extract(iv)
            seq_str = str(seq_list[0]) if seq_list else ""

            if pssm_ids:
                seen_pids: set[str] = set()
                for raw_pid in pssm_ids:
                    pid = str(raw_pid)
                    if pid in seen_pids:
                        continue
                    seen_pids.add(pid)
                    prec = self._pssms.get(pid)
                    if prec is None:
                        raise ValueError(f"PSSM not found: {pid}")
                    pssm_snapshots.append(
                        {
                            "id": prec["id"],
                            "name": prec["name"],
                            "_df": prec["_df"].copy(),
                        }
                    )

        self.check_view(view_token)

        coll_motifs: list[tuple[str, Any, str | None]] = []
        if collection_id is not None and str(collection_id).strip():
            cid = str(collection_id).strip()
            with self._moodspy_lock:
                rec = self._motif_collections.get(cid)
                if rec is None:
                    raise KeyError(f"Motif collection not found: {cid}")
                motif_by_label = rec["motif_by_label"]
                motif_sigs = rec.get("_motif_sigs", {})
                if motif_labels:
                    seen_lbls: set[str] = set()
                    for raw_lbl in motif_labels:
                        lbl = str(raw_lbl)
                        if lbl in seen_lbls:
                            continue
                        seen_lbls.add(lbl)
                        m = motif_by_label.get(lbl)
                        if m is None:
                            raise KeyError(f"Motif '{lbl}' not found in collection '{cid}'.")
                        coll_motifs.append((lbl, m, motif_sigs.get(lbl)))
                else:
                    for lbl in rec["labels"]:
                        coll_motifs.append((str(lbl), motif_by_label[lbl], motif_sigs.get(lbl)))

        if not pssm_snapshots and not coll_motifs:
            raise ValueError("Select at least one motif to scan.")

        self.check_view(view_token)
        mp = import_moodspy(self.moodspy_dir)

        motif_items: list[dict[str, Any]] = []
        seen_out_labels: dict[str, int] = {}

        def _unique_label(raw_label: str) -> str:
            cnt = seen_out_labels.get(raw_label, 0)
            seen_out_labels[raw_label] = cnt + 1
            return raw_label if cnt == 0 else f"{raw_label}.{cnt}"

        for prec in pssm_snapshots:
            m = pssm_record_to_moodspy_motif(prec, mp)
            ulbl = _unique_label(str(prec["id"]))
            motif_items.append(
                {
                    "motif": m,
                    "label": ulbl,
                    "display_name": str(prec["name"]),
                    "pssm_id": str(prec["id"]),
                    "sig": _motif_signature(m, ulbl),
                }
            )

        for raw_lbl, m, cached_sig in coll_motifs:
            ulbl = _unique_label(raw_lbl)
            disp = str(getattr(m, "name", "") or getattr(m, "id", "") or raw_lbl)
            sig = cached_sig if (cached_sig is not None and ulbl == raw_lbl) else _motif_signature(m, ulbl)
            motif_items.append(
                {
                    "motif": m,
                    "label": ulbl,
                    "display_name": disp,
                    "pssm_id": None,
                    "sig": sig,
                }
            )

        self.check_view(view_token)
        result = scan_sequence_with_moodspy(
            seq_str=seq_str,
            chrom=resolved_chrom,
            start=s,
            end=e,
            motif_items=motif_items,
            p_cutoff=p_cutoff,
            bg=bg,
            remove_overlaps=remove_overlaps,
            strand_mode=strand_mode,
            max_hits=max_hits,
            scanner_cache=self._moodspy_scanner_cache,
            scanner_cache_lock=self._moodspy_scanner_lock,
            moodspy_dir=self.moodspy_dir,
        )
        self.check_view(view_token)
        return result
