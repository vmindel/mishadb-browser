"""DB runtime: reload, load/unload dataset, switch DB, with snapshot and rollback of engine state."""

from __future__ import annotations

import gc
from pathlib import Path
from typing import Any, NamedTuple

import pymisha as pm

from . import worker
from .engine_common import _clear_gvtrack_cache_safe
from .pssm import load_db_pssms


class _MountState(NamedTuple):
    """What was mounted before a load or switch, kept so that a failure can be rolled back."""

    db_path: str
    datasets: list[str]
    genome_name: str
    catalog: dict[str, Any]  # from _snapshot_catalog_locked()


class DBRuntimeMixin:
    """Dataset mounting, DB switching, reload and rollback. Mixed into MishaEngine."""

    def reload_db(self) -> dict[str, Any]:
        """Refresh the whole catalog after tracks / interval sets changed on disk."""
        with self._lock:
            snap = self._snapshot_catalog_locked()
            try:
                pm.gdb_reload()
                try:
                    self._load_catalog_locked()
                except Exception:
                    self._restore_catalog_snapshot_locked(snap)
                    raise
                db_pssms = load_db_pssms(Path(self.db_path))
                self._pssms = {k: v for k, v in self._pssms.items() if v["source"] != "db"}
                self._pssms.update(db_pssms)
                active_db = self.db_path
            finally:
                self._clear_vplot_2d_cache_locked(None)
                self._clear_hic_cache_locked(None)
                self._invalidate_after_mount_change_locked(prune_vtracks=True)
        self._refresh_db_motif_collections(
            active_db,
            enforce_roots=(self.db_root is not None or self.motifs_root is not None),
        )
        # Gene index is invalidated instantaneously by _catalog_version mismatch.
        self._start_gene_index_build()
        return self.get_metadata()

    # ------------------------------------------------------------------
    # Runtime DB switching & dataset mounting
    # ------------------------------------------------------------------

    def get_db_capabilities(self) -> dict[str, Any]:
        with self._lock:
            return {
                "allow_runtime_db_switch": bool(self.allow_runtime_db_switch),
                "db_root": str(self.db_root) if self.db_root is not None else None,
                "db_path": self.db_path,
                "datasets": list(self.datasets),
            }

    def _validate_runtime_db_path(self, raw_path: str | Path, *, kind: str = "dir") -> Path:
        """Validate a directory for runtime DB discovery, dataset mounting, or root DB switching."""
        if not self.allow_runtime_db_switch:
            raise PermissionError(
                "Runtime DB switching and dataset mounting are disabled on non-loopback servers. "
                "Start misha-browser with --db-root DIR or --allow-db-switch."
            )
        if not raw_path or not str(raw_path).strip():
            raise ValueError(f"{kind.capitalize()} path cannot be empty.")
        p = Path(str(raw_path).strip()).expanduser().resolve()
        if self.db_root is not None:
            root_res = self.db_root.expanduser().resolve()
            try:
                p.relative_to(root_res)
            except ValueError as exc:
                raise PermissionError(
                    f"Path '{p}' is outside the configured --db-root ('{root_res}')."
                ) from exc
        if not p.exists():
            raise FileNotFoundError(f"Path does not exist: {p}")
        if not p.is_dir():
            raise ValueError(f"Path is not a directory: {p}")
        if kind == "db":
            if not ((p / "chrom_sizes.txt").is_file() or (p / "seq").is_dir()):
                raise ValueError(
                    f"Directory does not look like a Misha root DB (missing chrom_sizes.txt or seq/): {p}"
                )
        elif kind == "dataset":
            if not (
                (p / "tracks").is_dir()
                or (p / "intervals").is_dir()
                or (p / "chrom_sizes.txt").is_file()
            ):
                raise ValueError(
                    f"Directory does not look like a Misha dataset (missing tracks/, intervals/, or chrom_sizes.txt): {p}"
                )
        return p

    def _rebind_all_vtracks_locked(self) -> None:
        """Re-create all session user and model vtracks after a gsetroot/rebuild."""
        for vt_name, spec in list(self._user_vtracks.items()):
            try:
                pm.gvtrack_create(vt_name, src=spec.get("src"), **worker.vtrack_kwargs(spec))
            except Exception:
                del self._user_vtracks[vt_name]
        for vt_name, spec in list(self._model_vtracks.items()):
            mrec = self._models.get(spec.get("model_alias"))
            if mrec is None:
                del self._model_vtracks[vt_name]
                continue
            try:
                self._bind_model_vtrack_locked(
                    vt_name=vt_name,
                    rec=mrec,
                    head=spec["head"],
                    func=spec["func"],
                    stride=spec.get("stride") or mrec["stride"],
                    edit_id=spec.get("edit_id"),
                    anchor=spec.get("anchor"),
                    sshift=int(spec.get("sshift", 0)),
                    eshift=int(spec.get("eshift", 0)),
                )
            except Exception:
                del self._model_vtracks[vt_name]

    def _prune_dangling_user_vtracks_locked(self) -> None:
        """Remove session user vtracks whose source track or interval set no longer exists."""
        for vt_name, spec in list(self._user_vtracks.items()):
            src = spec.get("src")
            if not src:
                continue
            try:
                exists = bool(pm.gtrack_exists(src) or pm.gintervals_exists(src))
            except Exception:
                exists = False
            if not exists:
                try:
                    pm.gvtrack_rm(vt_name)
                except Exception:
                    pass
                del self._user_vtracks[vt_name]

    def _snapshot_catalog_locked(self) -> dict[str, Any]:
        return {
            "gdb_info": self.gdb_info,
            "chromosomes": self.chromosomes,
            "chrom_sizes": self.chrom_sizes,
            "_chrom_aliases": self._chrom_aliases,
            "_track_names": self._track_names,
            "_track_info_cache": self._track_info_cache,
            "_track_header_cache": self._track_header_cache,
            "_interval_names": self._interval_names,
            "exons_set": self.exons_set,
            "tss_set": self.tss_set,
            "utr5_set": self.utr5_set,
            "utr3_set": self.utr3_set,
            "cytoband_set": self.cytoband_set,
            "gene_label_col": self.gene_label_col,
        }

    def _restore_catalog_snapshot_locked(self, snap: dict[str, Any]) -> None:
        self.gdb_info = snap["gdb_info"]
        self.chromosomes = snap["chromosomes"]
        self.chrom_sizes = snap["chrom_sizes"]
        self._chrom_aliases = snap["_chrom_aliases"]
        self._track_names = snap["_track_names"]
        self._track_info_cache = snap["_track_info_cache"]
        self._track_header_cache = snap["_track_header_cache"]
        self._interval_names = snap["_interval_names"]
        self.exons_set = snap["exons_set"]
        self.tss_set = snap["tss_set"]
        self.utr5_set = snap["utr5_set"]
        self.utr3_set = snap["utr3_set"]
        self.cytoband_set = snap["cytoband_set"]
        self.gene_label_col = snap["gene_label_col"]

    def _bump_catalog_version_and_clear_caches_locked(self) -> None:
        """Atomically advance _catalog_version and clear catalog caches. Caller holds self._lock."""
        with self._cache_lock:
            self._catalog_version += 1
            self._iv_cache.clear()
            self._iv_columns_cache.clear()
            self._gene_chrom_cache.clear()
            self._cytoband_cache.clear()
            self._clear_interval_sets()

    # ------------------------------------------------------------------
    # Shared mount / rollback steps (callers hold self._lock)
    # ------------------------------------------------------------------

    def _capture_mount_state_locked(self) -> _MountState:
        return _MountState(
            db_path=self.db_path,
            datasets=list(self.datasets),
            genome_name=self.genome_name,
            catalog=self._snapshot_catalog_locked(),
        )

    def _remount_datasets_locked(
        self, datasets: list[str], mounted: list[str]
    ) -> list[tuple[str, Exception]]:
        """Load datasets one by one, appending successes to ``mounted``; return the failures."""
        failures: list[tuple[str, Exception]] = []
        for ds in datasets:
            try:
                pm.gdataset_load(ds)
                mounted.append(ds)
            except Exception as exc:
                failures.append((ds, exc))
        return failures

    def _reload_catalog_or_restore_locked(self, snap: dict[str, Any]) -> Exception | None:
        """Re-read the catalog; if that fails put ``snap`` back and return the error."""
        try:
            self._load_catalog_locked()
        except Exception as exc:
            self._restore_catalog_snapshot_locked(snap)
            return exc
        return None

    def _invalidate_after_mount_change_locked(self, *, prune_vtracks: bool = False) -> None:
        """Forget everything derived from the previous mounts (pymisha, engine caches, worker)."""
        _clear_gvtrack_cache_safe()
        if prune_vtracks:
            self._prune_dangling_user_vtracks_locked()
        self._bump_catalog_version_and_clear_caches_locked()
        self._reset_worker_pool_locked()

    def _rollback_failed_load_locked(self, resolved_str: str, prev: _MountState) -> list[str]:
        """Take ``resolved_str`` out again after its catalog refresh failed; return rollback issues."""
        rollback_errors: list[str] = []
        unloaded = False
        if hasattr(pm, "gdataset_unload"):
            try:
                pm.gdataset_unload(resolved_str)
                unloaded = True
            except Exception as rb_exc:
                rollback_errors.append(f"gdataset_unload failed: {rb_exc}")
        if not unloaded:
            root_ok = False
            try:
                pm.gsetroot(self.db_path)
                root_ok = True
            except Exception as rb_exc:
                rollback_errors.append(f"gsetroot rollback failed: {rb_exc}")
            if root_ok:
                restored: list[str] = []
                for ds, ds_exc in self._remount_datasets_locked(prev.datasets, restored):
                    rollback_errors.append(f"failed to remount '{ds}': {ds_exc}")
                self.datasets = restored
                cat_exc = self._reload_catalog_or_restore_locked(prev.catalog)
                if cat_exc is not None:
                    rollback_errors.append(f"catalog reload failed: {cat_exc}")
                if restored != prev.datasets:
                    self._prune_dangling_user_vtracks_locked()
                self._rebind_all_vtracks_locked()
            else:
                self._restore_catalog_snapshot_locked(prev.catalog)
        else:
            cat_exc = self._reload_catalog_or_restore_locked(prev.catalog)
            if cat_exc is not None:
                rollback_errors.append(f"catalog reload failed: {cat_exc}")
        return rollback_errors

    def _rollback_failed_switch_locked(self, prev: _MountState) -> Exception | None:
        """Go back to ``prev``. Returns None, or why the previous root could not be re-connected."""
        try:
            pm.gsetroot(prev.db_path)
        except Exception as rb_exc:
            return rb_exc

        self.db_path = prev.db_path
        self.genome_name = prev.genome_name
        _clear_gvtrack_cache_safe()
        restored_datasets: list[str] = []
        self._remount_datasets_locked(prev.datasets, restored_datasets)  # failures: left unmounted
        self.datasets = restored_datasets
        catalog_ok = self._reload_catalog_or_restore_locked(prev.catalog) is None
        if catalog_ok:
            # Same DB, caches may stay warm: keep the label already resolved for it.
            self.gene_label_col = prev.catalog["gene_label_col"]
        if restored_datasets != prev.datasets:
            self._prune_dangling_user_vtracks_locked()
            self._bump_catalog_version_and_clear_caches_locked()
            self._reset_worker_pool_locked()
        elif not catalog_ok:
            self._bump_catalog_version_and_clear_caches_locked()
            self._reset_worker_pool_locked()
        self._rebind_all_vtracks_locked()
        return None

    def discover_dbs_in_dir(self, raw_path: str | Path) -> dict[str, Any]:
        """Scan a directory and its immediate subdirectories for Misha root DBs and datasets."""
        target = self._validate_runtime_db_path(raw_path, kind="dir")
        root_res = self.db_root.expanduser().resolve() if self.db_root is not None else None

        candidates: list[Path] = [target]
        try:
            subdirs = sorted(target.iterdir(), key=lambda x: x.name.lower())
        except OSError:
            subdirs = []
        for entry in subdirs:
            if entry.name.startswith("."):
                continue
            try:
                if not entry.is_dir():
                    continue
                res = entry.resolve()
            except OSError:
                continue
            if root_res is not None:
                try:
                    res.relative_to(root_res)
                except ValueError:
                    continue
            candidates.append(res)

        with self._lock:
            cur_db = self.db_path
            cur_datasets = set(self.datasets)

        seen: set[str] = set()
        databases: list[dict[str, Any]] = []
        datasets: list[dict[str, Any]] = []
        for cand in candidates:
            cstr = str(cand)
            if cstr in seen:
                continue
            seen.add(cstr)
            has_chrom_sizes = (cand / "chrom_sizes.txt").is_file()
            has_seq = (cand / "seq").is_dir()
            has_tracks = (cand / "tracks").is_dir()
            has_intervals = (cand / "intervals").is_dir()
            if has_chrom_sizes or has_seq:
                databases.append(
                    {
                        "name": cand.name,
                        "path": cstr,
                        "has_tracks": has_tracks,
                        "has_intervals": has_intervals,
                        "has_seq": has_seq,
                        "is_current": cstr == cur_db,
                    }
                )
            if has_tracks or has_intervals:
                datasets.append(
                    {
                        "name": cand.name,
                        "path": cstr,
                        "has_tracks": has_tracks,
                        "has_intervals": has_intervals,
                        "is_root_db": has_chrom_sizes or has_seq,
                        "is_current_root": cstr == cur_db,
                        "is_mounted": cstr in cur_datasets,
                    }
                )

        return {
            "path": str(target),
            "databases": databases,
            "datasets": datasets,
            "db_caps": self.get_db_capabilities(),
        }

    def load_dataset(self, raw_path: str | Path) -> dict[str, Any]:
        """Mount an additional same-genome Misha dataset without disturbing session state."""
        resolved = self._validate_runtime_db_path(raw_path, kind="dataset")
        resolved_str = str(resolved)
        already_loaded = False

        with self._lock:
            if resolved_str == self.db_path:
                raise ValueError(f"Directory is already the active root DB: {resolved_str}")
            if resolved_str in self.datasets:
                already_loaded = True
            else:
                prev = self._capture_mount_state_locked()
                try:
                    pm.gdataset_load(resolved_str)
                except Exception as exc:
                    raise ValueError(f"Failed to load dataset '{resolved_str}': {exc}") from exc
                try:
                    self._load_catalog_locked()
                except Exception as exc:
                    rollback_errors = self._rollback_failed_load_locked(resolved_str, prev)
                    self._invalidate_after_mount_change_locked()
                    rb_note = (
                        f" (rollback issues: {'; '.join(rollback_errors)})"
                        if rollback_errors
                        else ""
                    )
                    raise ValueError(
                        f"Failed to refresh catalog after loading dataset '{resolved_str}': {exc}{rb_note}"
                    ) from exc

                self.datasets.append(resolved_str)
                self._invalidate_after_mount_change_locked()

        if not already_loaded:
            self._refresh_gene_index_async()
            self.warm_worker()

        meta = self.get_metadata()
        meta["loaded_dataset"] = resolved_str
        meta["already_loaded"] = already_loaded
        return meta

    def unload_dataset(self, raw_path: str | Path) -> dict[str, Any]:
        """Unmount a currently mounted Misha dataset and refresh catalog/worker."""
        if not self.allow_runtime_db_switch:
            raise PermissionError(
                "Runtime DB switching and dataset mounting are disabled on non-loopback servers. "
                "Start misha-browser with --db-root DIR or --allow-db-switch."
            )
        if not raw_path or not str(raw_path).strip():
            raise ValueError("Dataset path cannot be empty.")
        resolved_path = Path(str(raw_path).strip()).expanduser().resolve()
        if self.db_root is not None:
            root_res = self.db_root.expanduser().resolve()
            try:
                resolved_path.relative_to(root_res)
            except ValueError as exc:
                raise PermissionError(
                    f"Path '{resolved_path}' is outside the configured --db-root ('{root_res}')."
                ) from exc
        resolved_str = str(resolved_path)

        with self._lock:
            if resolved_str not in self.datasets:
                raise ValueError(f"Dataset is not currently mounted: {resolved_str}")
            remaining = [d for d in self.datasets if d != resolved_str]
            snap = self._snapshot_catalog_locked()
            catalog_err: Exception | None = None

            need_rebuild = not hasattr(pm, "gdataset_unload")
            if not need_rebuild:
                try:
                    pm.gdataset_unload(resolved_str)
                except Exception:
                    need_rebuild = True

            if need_rebuild:
                loaded_remaining: list[str] = []
                remount_errors: list[str] = []
                gsetroot_ok = False
                rebuild_err: Exception | None = None
                try:
                    pm.gsetroot(self.db_path)
                    gsetroot_ok = True
                    for ds, ds_exc in self._remount_datasets_locked(remaining, loaded_remaining):
                        remount_errors.append(f"{ds}: {ds_exc}")
                except Exception as exc:
                    rebuild_err = exc
                finally:
                    if gsetroot_ok:
                        self.datasets = loaded_remaining
                    _clear_gvtrack_cache_safe()
                    catalog_err = self._reload_catalog_or_restore_locked(snap)
                    if gsetroot_ok:
                        self._prune_dangling_user_vtracks_locked()
                        self._rebind_all_vtracks_locked()
                    self._bump_catalog_version_and_clear_caches_locked()
                    self._reset_worker_pool_locked()
                if rebuild_err is not None:
                    raise ValueError(
                        f"Failed to rebuild DB root '{self.db_path}' while unloading dataset '{resolved_str}': {rebuild_err}"
                    ) from rebuild_err
                problems: list[str] = []
                if remount_errors:
                    problems.append(f"failed to remount dataset(s): {'; '.join(remount_errors)}")
                if catalog_err is not None:
                    problems.append(f"failed to refresh catalog: {catalog_err}")
                if problems:
                    raise ValueError(
                        f"Unloaded '{resolved_str}', but {' and '.join(problems)}"
                    ) from catalog_err
            else:
                self.datasets = remaining
                catalog_err = self._reload_catalog_or_restore_locked(snap)
                self._invalidate_after_mount_change_locked(prune_vtracks=True)
                if catalog_err is not None:
                    raise ValueError(
                        f"Unloaded '{resolved_str}', but failed to refresh catalog: {catalog_err}"
                    ) from catalog_err

        self._refresh_gene_index_async()
        self.warm_worker()
        meta = self.get_metadata()
        meta["unloaded_dataset"] = resolved_str
        return meta

    def _clear_session_state_locked(self, *, clear_frags: bool) -> bool:
        """Clear session vtracks, models, edits, 2D/Hi-C caches (and optionally frag stores)."""
        for vt_name in list(self._user_vtracks):
            try:
                pm.gvtrack_rm(vt_name)
            except Exception:
                pass
        for vt_name in list(self._model_vtracks):
            try:
                pm.gvtrack_rm(vt_name)
            except Exception:
                pass
        had_models = bool(self._models)
        self._user_vtracks.clear()
        self._models.clear()
        self._model_vtracks.clear()
        self._seq_edits.clear()
        self._clear_vplot_2d_cache_locked(None)
        self._clear_hic_cache_locked(None)
        if clear_frags:
            with self._frag_lock:
                self._frag_stores.clear()
        return had_models

    def switch_db(
        self,
        raw_db_path: str | Path,
        raw_datasets: list[str] | None = None,
    ) -> dict[str, Any]:
        """Atomically switch the active Misha root DB (with rollback on failure)."""
        new_db = str(self._validate_runtime_db_path(raw_db_path, kind="db"))
        new_datasets: list[str] = []
        for ds in (raw_datasets or []):
            ds_s = str(ds).strip()
            if not ds_s:
                continue
            ds_res = str(self._validate_runtime_db_path(ds_s, kind="dataset"))
            if ds_res != new_db and ds_res not in new_datasets:
                new_datasets.append(ds_res)

        had_models = False
        with self._lock:
            prev = self._capture_mount_state_locked()

            try:
                pm.gsetroot(new_db)
                for ds in new_datasets:
                    pm.gdataset_load(ds)
                _clear_gvtrack_cache_safe()
                self.db_path = new_db
                self.datasets = new_datasets
                self.genome_name = self._read_genome_name()
                self._load_catalog_locked()
            except Exception as exc:
                root_err = self._rollback_failed_switch_locked(prev)
                if root_err is None:
                    raise ValueError(f"Failed to switch DB to '{new_db}': {exc}") from exc

                # Rollback gsetroot(prev.db_path) failed: do not restore its catalog
                # snapshot while pymisha's active root may still point at new_db.
                self._clear_session_state_locked(clear_frags=True)
                self._invalidate_after_mount_change_locked()
                raise ValueError(
                    f"Failed to switch DB to '{new_db}': {exc}. "
                    f"Rollback to '{prev.db_path}' also failed ({root_err}); database state may be degraded."
                ) from exc

            had_models = self._clear_session_state_locked(clear_frags=(new_db != prev.db_path))
            self._bump_catalog_version_and_clear_caches_locked()

            self._pssms = {k: v for k, v in self._pssms.items() if v["source"] != "db"}
            self._pssms.update(load_db_pssms(Path(self.db_path)))

            self._reset_worker_pool_locked()

        if had_models:
            gc.collect()
            try:
                import torch

                if torch.cuda.is_available():
                    torch.cuda.empty_cache()
                elif hasattr(torch, "mps") and hasattr(torch.backends, "mps") and torch.backends.mps.is_available():
                    torch.mps.empty_cache()
            except Exception:
                pass

        self._refresh_db_motif_collections(new_db, enforce_roots=True)
        self._refresh_gene_index_async()
        self.warm_worker()
        return self.get_metadata()
