"""Model registry: discover/load/update/unload models, model virtual tracks and sequence edits."""

from __future__ import annotations

import gc
import re
from pathlib import Path
from typing import Any

import pymisha as pm

from .engine_common import _clear_gvtrack_cache_safe
from .models import (
    MODEL_VTRACK_FUNCS,
    build_model_record,
    build_sequence_edit,
    default_alphagenome_max_windows,
    default_model_vtrack_name,
    discover_cuthead_directory,
    get_ml_capabilities,
    infer_organism_from_genome,
    inspect_alphagenome_heads,
    inspect_alphagenome_hic_heads,
    load_alphagenome_record,
    load_cherimoya_record,
    load_cuthead_record,
    pymisha_supports_models,
    recommended_heads_for,
    sanitize_alias,
    serialize_model_record,
    serialize_sequence_edit,
    validate_checkpoint_path,
)


_UNSET = object()


class ModelsMixin:
    """Model registry, model virtual tracks and sequence edits. Mixed into MishaEngine."""

    def _next_runner_uid_locked(self) -> int:
        self._runner_seq += 1
        return self._runner_seq

    # ------------------------------------------------------------------
    # ML model virtual tracks & in-silico sequence edits (pymisha >= 0.31)
    # ------------------------------------------------------------------

    def get_ml_capabilities(self) -> dict[str, Any]:
        with self._lock:
            max_model_windows = self.max_model_windows
            genome_name = self.genome_name
            chrom_sizes = dict(self.chrom_sizes)
        return get_ml_capabilities(
            pymisha_nn_dir=self.pymisha_nn_dir,
            cuthead_pkg_dir=self.cuthead_pkg_dir,
            allow_runtime_load=self.allow_runtime_model_load,
            models_root=str(self.models_root) if self.models_root is not None else None,
            max_model_windows=max_model_windows,
            default_batch_size=self.default_model_batch_size,
            genome_name=genome_name,
            chrom_sizes=chrom_sizes,
        )

    def set_max_model_windows(self, max_windows: int) -> int:
        n = max(1, min(4096, int(max_windows)))
        with self._lock:
            self.max_model_windows = n
        return n

    def list_models(self) -> list[dict[str, Any]]:
        with self._lock:
            return [
                serialize_model_record(rec, self._model_vtracks, self.max_model_windows)
                for rec in self._models.values()
            ]

    def list_model_vtracks(self) -> list[dict[str, Any]]:
        with self._lock:
            return [dict(v) for v in self._model_vtracks.values()]

    def list_seq_edits(self) -> list[dict[str, Any]]:
        with self._lock:
            return [serialize_sequence_edit(e) for e in self._seq_edits.values()]

    def _drop_model_caches_locked(self, alias: str | None = None) -> None:
        """Forget every cached prediction of one model alias (or of all of them)."""
        self._clear_vplot_2d_cache_locked(alias)
        self._clear_hic_cache_locked(alias)

    def _clear_alias_vtracks_locked(self, alias: str) -> None:
        for vt_name in [k for k, v in self._model_vtracks.items() if v.get("model_alias") == alias]:
            try:
                pm.gvtrack_rm(vt_name)
            except Exception:
                pass
            del self._model_vtracks[vt_name]

    def register_model_object(
        self,
        alias: str,
        model_obj: Any,
        *,
        adapter: str = "custom",
        path: str | None = None,
        stride: int | None = None,
    ) -> dict[str, Any]:
        """Register an already-instantiated pymisha model object or ModelRunner."""
        if not pymisha_supports_models():
            raise RuntimeError(
                f"Model virtual tracks require pymisha >= 0.31.0 (installed: {getattr(pm, '__version__', 'unknown')})."
            )
        if adapter == "custom" and (
            type(model_obj).__name__ == "AlphaGenomeRunner"
            or (hasattr(model_obj, "catalog") and hasattr(model_obj, "organism_index"))
        ):
            adapter = "alphagenome"
        rec = build_model_record(
            alias=alias,
            adapter=adapter,
            runner=model_obj,
            path=path or getattr(model_obj, "checkpoint_path", None),
            stride=stride,
        )
        with self._lock:
            replaced = rec["alias"] in self._models
            self._clear_alias_vtracks_locked(rec["alias"])
            if replaced:
                self._drop_model_caches_locked(rec["alias"])
                _clear_gvtrack_cache_safe()
            rec["_runner_uid"] = self._next_runner_uid_locked()
            self._models[rec["alias"]] = rec
            return serialize_model_record(rec, self._model_vtracks, self.max_model_windows)

    def discover_models_in_dir(self, path: str, *, from_cli: bool = False) -> dict[str, Any]:
        """Scan a directory for CutHeadV4 run subdirectories and Cherimoya `.torch` checkpoints."""
        p = validate_checkpoint_path(
            path,
            allow_runtime_load=self.allow_runtime_model_load,
            models_root=self.models_root,
            from_cli=from_cli,
        )
        if not p.is_dir():
            raise ValueError(f"Expected a directory to scan, got file: {p}")

        root_res = self.models_root.expanduser().resolve() if (not from_cli and self.models_root is not None) else None

        def _within_root(cand_path: Path) -> bool:
            if root_res is None:
                return True
            try:
                cand_path.resolve().relative_to(root_res)
                return True
            except (OSError, ValueError):
                return False

        cuthead_runs: dict[str, str] = {}
        try:
            raw_runs = discover_cuthead_directory(p, pymisha_nn_dir=self.pymisha_nn_dir)
            for name, ckpt in raw_runs.items():
                if _within_root(Path(ckpt)):
                    cuthead_runs[name] = ckpt
        except Exception:
            # Pure filesystem fallback when pymisha_nn / torch isn't installed yet
            for entry in sorted(p.iterdir()):
                if entry.name.startswith(".") or not entry.is_dir() or not _within_root(entry):
                    continue
                for cand in (
                    entry / "model" / f"{entry.name}.best.pt",
                    entry / "model" / "best.pt",
                    entry / f"{entry.name}.best.pt",
                    entry / "best.pt",
                ):
                    if cand.is_file() and _within_root(cand):
                        cuthead_runs[entry.name] = str(cand)
                        break
                else:
                    mdir = entry / "model"
                    if mdir.is_dir() and _within_root(mdir):
                        pts = [pt for pt in sorted(mdir.glob("*.best.pt")) if _within_root(pt)]
                        if len(pts) == 1:
                            cuthead_runs[entry.name] = str(pts[0])

        cherimoya_files: dict[str, str] = {}
        for f in sorted(p.glob("*.torch")):
            if f.is_file() and _within_root(f):
                cherimoya_files[f.stem] = str(f)
        for sub in sorted(p.iterdir()):
            if sub.is_dir() and not sub.name.startswith(".") and _within_root(sub):
                for f in sorted(sub.glob("*.torch")):
                    if f.is_file() and _within_root(f) and f.stem not in cherimoya_files:
                        cherimoya_files[f.stem] = str(f)

        alphagenome_files: dict[str, str] = {}
        for pattern in ("*.safetensors", "*.pth"):
            for f in sorted(p.glob(pattern)):
                if f.is_file() and _within_root(f) and f.stem not in alphagenome_files:
                    alphagenome_files[f.stem] = str(f)
        for sub in sorted(p.iterdir()):
            if sub.is_dir() and not sub.name.startswith(".") and _within_root(sub):
                for pattern in ("*.safetensors", "*.pth"):
                    for f in sorted(sub.glob(pattern)):
                        if f.is_file() and _within_root(f) and f.stem not in alphagenome_files:
                            alphagenome_files[f.stem] = str(f)

        return {
            "path": str(p),
            "cuthead_runs": [
                {"name": name, "alias": sanitize_alias(name), "path": ckpt}
                for name, ckpt in cuthead_runs.items()
            ],
            "cherimoya_checkpoints": [
                {"name": name, "alias": sanitize_alias(name), "path": ckpt}
                for name, ckpt in cherimoya_files.items()
            ],
            "alphagenome_weights": [
                {"name": name, "alias": sanitize_alias(f"ag_{name}"), "path": ckpt}
                for name, ckpt in alphagenome_files.items()
            ],
        }

    def load_model(
        self,
        *,
        adapter: str,
        path: str,
        alias: str | None = None,
        cond: int | str = 0,
        bias_center: str | float | None = None,
        track_idx: int = 0,
        group_idx: int | None = None,
        in_window: int | None = None,
        out_window: int | None = None,
        out_span: int | None = None,
        organism: str | None = None,
        resolution: int | None = None,
        metadata_path: str | None = None,
        max_windows: int | None = None,
        rc_average: bool | None = None,
        device: str | None = None,
        amp_dtype: str | None = None,
        batch_size: int | None = None,
        stride: int | None = None,
        names: list[str] | None = None,
        allow_unsafe_pickle: bool | None = None,
        from_cli: bool = False,
    ) -> list[dict[str, Any]]:
        """Load one or more ML checkpoints (CutHeadV4, Cherimoya, or AlphaGenome)."""
        if not pymisha_supports_models():
            raise RuntimeError(
                f"Model virtual tracks require pymisha >= 0.31.0 (installed: {getattr(pm, '__version__', 'unknown')})."
            )
        p = validate_checkpoint_path(
            path,
            allow_runtime_load=self.allow_runtime_model_load,
            models_root=self.models_root,
            from_cli=from_cli,
        )
        eff_dev = device or self.default_model_device
        eff_amp = self.default_model_amp if amp_dtype is None else amp_dtype
        eff_bs = int(batch_size) if batch_size is not None else self.default_model_batch_size
        if from_cli:
            eff_unsafe = bool(self.allow_unsafe_pickle if allow_unsafe_pickle is None else allow_unsafe_pickle)
        else:
            eff_unsafe = bool(self.allow_unsafe_pickle and allow_unsafe_pickle)

        adapter_l = str(adapter or "cuthead").strip().lower()
        eff_rc = (False if adapter_l == "alphagenome" else True) if rc_average is None else bool(rc_average)
        loaded_records: list[dict[str, Any]] = []
        with self._lock:
            start_db_path = self.db_path
            start_genome_name = self.genome_name
            start_chrom_sizes = dict(self.chrom_sizes)

        if adapter_l == "cuthead_runs" or (
            adapter_l == "cuthead"
            and p.is_dir()
            and not (p / "best.pt").is_file()
            and not list(p.glob("*.best.pt"))
            and not (p / "model").is_dir()
        ):
            runs = discover_cuthead_directory(p, pymisha_nn_dir=self.pymisha_nn_dir)
            selected = list(runs.keys())
            if names:
                missing = [n for n in names if n not in runs]
                if missing:
                    raise ValueError(f"Requested run(s) not found in {p}: {missing}")
                selected = list(names)
            seen_aliases: dict[str, str] = {}
            for run_name in selected:
                run_alias = sanitize_alias(run_name)
                if run_alias in seen_aliases:
                    raise ValueError(
                        f"Runs '{seen_aliases[run_alias]}' and '{run_name}' sanitize to the same alias '{run_alias}'."
                    )
                seen_aliases[run_alias] = run_name
            for run_name in selected:
                run_ckpt = validate_checkpoint_path(
                    runs[run_name],
                    allow_runtime_load=self.allow_runtime_model_load,
                    models_root=self.models_root,
                    from_cli=from_cli,
                )
                rec = load_cuthead_record(
                    run_ckpt,
                    alias=sanitize_alias(run_name),
                    cond=cond,
                    bias_center=bias_center,
                    rc_average=eff_rc,
                    device=eff_dev,
                    amp_dtype=eff_amp,
                    batch_size=eff_bs,
                    stride=stride,
                    pymisha_nn_dir=self.pymisha_nn_dir,
                    cuthead_pkg_dir=self.cuthead_pkg_dir,
                    allow_runtime_load=self.allow_runtime_model_load,
                    models_root=self.models_root,
                    from_cli=from_cli,
                )
                loaded_records.append(rec)
        elif adapter_l == "cuthead":
            rec = load_cuthead_record(
                p,
                alias=alias,
                cond=cond,
                bias_center=bias_center,
                rc_average=eff_rc,
                device=eff_dev,
                amp_dtype=eff_amp,
                batch_size=eff_bs,
                stride=stride,
                pymisha_nn_dir=self.pymisha_nn_dir,
                cuthead_pkg_dir=self.cuthead_pkg_dir,
                allow_runtime_load=self.allow_runtime_model_load,
                models_root=self.models_root,
                from_cli=from_cli,
            )
            loaded_records.append(rec)
        elif adapter_l == "cherimoya":
            rec = load_cherimoya_record(
                p,
                alias=alias,
                in_window=2114 if in_window is None else int(in_window),
                out_window=1000 if out_window is None else int(out_window),
                track_idx=track_idx,
                group_idx=group_idx,
                rc_average=eff_rc,
                device=eff_dev,
                amp_dtype=eff_amp,
                batch_size=eff_bs,
                stride=stride,
                allow_unsafe_pickle=eff_unsafe,
                pymisha_nn_dir=self.pymisha_nn_dir,
            )
            loaded_records.append(rec)
        elif adapter_l == "alphagenome":
            req_org = str(organism or "auto").strip().lower()
            eff_org = (
                infer_organism_from_genome(start_genome_name, start_chrom_sizes)
                if req_org in ("", "auto")
                else req_org
            )
            rec = load_alphagenome_record(
                p,
                alias=alias,
                organism=eff_org,
                in_window=131_072 if in_window is None else int(in_window),
                out_span=out_span,
                resolution=1 if resolution is None else int(resolution),
                metadata_path=metadata_path,
                rc_average=eff_rc,
                device=eff_dev,
                amp_dtype=eff_amp,
                # Leave batch_size=None when unset so AlphaGenome picks its VRAM-safe default.
                batch_size=None if batch_size is None else int(batch_size),
                stride=stride,
                max_windows=max_windows,
                pymisha_nn_dir=self.pymisha_nn_dir,
                allow_runtime_load=self.allow_runtime_model_load,
                models_root=self.models_root,
                from_cli=from_cli,
            )
            loaded_records.append(rec)
        else:
            raise ValueError(
                f"Unsupported model adapter '{adapter}'. "
                "Supported: 'cuthead', 'cuthead_runs', 'cherimoya', 'alphagenome'."
            )

        out: list[dict[str, Any]] = []
        with self._lock:
            if self.db_path != start_db_path:
                loaded_records.clear()
                raise RuntimeError("Database switched while loading model; loaded model was discarded.")
            for rec in loaded_records:
                replaced = rec["alias"] in self._models
                self._clear_alias_vtracks_locked(rec["alias"])
                if replaced:
                    self._drop_model_caches_locked(rec["alias"])
                    _clear_gvtrack_cache_safe()
                rec["_runner_uid"] = self._next_runner_uid_locked()
                self._models[rec["alias"]] = rec
                out.append(serialize_model_record(rec, self._model_vtracks, self.max_model_windows))
        return out

    def _bind_model_vtrack_locked(
        self,
        vt_name: str,
        rec: dict[str, Any],
        head: str,
        func: str,
        stride: int | None,
        edit_id: str | None,
        anchor: Any = _UNSET,
        sshift: int = 0,
        eshift: int = 0,
    ) -> None:
        """Bind a pymisha model virtual track under self._lock."""
        runner = rec["runner"]
        # pymisha_nn ModelRunner keeps track_names minimal so probing only touches registered heads.
        if hasattr(runner, "track_names") and isinstance(runner.track_names, list):
            if head not in runner.track_names:
                runner.track_names.append(head)
        elif head not in [str(h) for h in getattr(runner, "track_names", [])]:
            raise ValueError(f"Head '{head}' is not in model '{rec['alias']}' track_names.")

        eff_stride = int(stride) if stride is not None else int(rec["stride"])
        vt_kwargs: dict[str, Any] = {
            "func": func,
            "head": head,
            "stride": eff_stride,
        }
        if sshift:
            vt_kwargs["sshift"] = int(sshift)
        if eshift:
            vt_kwargs["eshift"] = int(eshift)
        if edit_id is not None:
            edit_rec = self._seq_edits.get(edit_id)
            if edit_rec is None:
                raise ValueError(f"Unknown sequence edit '{edit_id}'.")
            vt_kwargs["edits"] = edit_rec["_df"]
            vt_kwargs["anchor"] = edit_rec["anchor"] if anchor is _UNSET else anchor

        pm.gvtrack_create(vt_name, runner, **vt_kwargs)

    def _reregister_alias_vtracks_locked(self, alias: str) -> None:
        rec = self._models[alias]
        for vt_name, spec in list(self._model_vtracks.items()):
            if spec.get("model_alias") != alias:
                continue
            self._bind_model_vtrack_locked(
                vt_name=vt_name,
                rec=rec,
                head=spec["head"],
                func=spec["func"],
                stride=spec.get("stride") or rec["stride"],
                edit_id=spec.get("edit_id"),
                anchor=spec.get("anchor"),
                sshift=int(spec.get("sshift", 0)),
                eshift=int(spec.get("eshift", 0)),
            )

    def update_model(
        self,
        alias: str,
        *,
        rc_average: bool | None = None,
        stride: int | None = None,
        batch_size: int | None = None,
        cond: int | str | None = None,
        track_idx: int | None = None,
        group_idx: int | None = None,
        organism: str | None = None,
        in_window: int | None = None,
        out_span: int | None = None,
        resolution: int | None = None,
        max_windows: int | None = None,
    ) -> dict[str, Any]:
        """Update inference settings on a loaded model without reloading weights from disk."""
        with self._infer_lock, self._lock:
            rec = self._models.get(alias)
            if rec is None:
                raise ValueError(f"Model not found: {alias}")
            runner = rec["runner"]

            # AlphaGenome config updates (organism / in_window / out_span / resolution) via weight-sharing view.
            do_ag_cfg = (
                rec["adapter"] == "alphagenome"
                and hasattr(runner, "_with_config")
                and any(v is not None for v in (organism, in_window, out_span, resolution))
            )
            ag_org_changed = False
            ag_geom_changed = False
            next_runner = runner
            if do_ag_cfg:
                req_org = organism
                if isinstance(req_org, str) and req_org.strip().lower() == "auto":
                    req_org = infer_organism_from_genome(self.genome_name, self.chrom_sizes)
                next_runner = runner._with_config(
                    organism=req_org,
                    in_window=in_window,
                    out_span=out_span,
                    resolution=resolution,
                    batch_size=batch_size,
                    stride=stride,
                    rc_average=rc_average,
                )
                ag_org_changed = int(next_runner.organism_index) != int(getattr(runner, "organism_index", -1))
                ag_geom_changed = (
                    int(next_runner.seq_len) != int(rec["seq_len"])
                    or int(next_runner.out_span) != int(rec["out_span"])
                    or int(next_runner.bin_size) != int(rec["bin_size"])
                )
                if not ag_org_changed:
                    # Validate existing vtracks remain legal at the new resolution (e.g. splice heads need 1 bp).
                    for spec in self._model_vtracks.values():
                        if spec.get("model_alias") == alias:
                            next_runner.validate_head(spec["head"])
                    next_runner.track_names = list(getattr(runner, "track_names", []))

            eff_out_span = int(next_runner.out_span) if do_ag_cfg else int(rec["out_span"])
            eff_bin_size = int(next_runner.bin_size) if do_ag_cfg else int(rec["bin_size"])

            # Validate all requested updates before mutating rec or runner.
            new_stride: int | None = None
            if stride is not None:
                st = int(stride)
                if st <= 0 or st > eff_out_span or st % eff_bin_size != 0:
                    raise ValueError(
                        f"stride={st} must be a positive multiple of bin_size={eff_bin_size} "
                        f"and <= output span ({eff_out_span} bp)."
                    )
                new_stride = st
            elif do_ag_cfg and ag_geom_changed:
                new_stride = int(getattr(next_runner, "stride", None) or eff_out_span)

            new_bs: int | None = None
            if batch_size is not None:
                new_bs = max(1, min(1024, int(batch_size)))
            elif do_ag_cfg and ag_geom_changed:
                new_bs = int(next_runner.batch_size)

            new_max_win: int | None = None
            if max_windows is not None:
                new_max_win = max(1, min(4096, int(max_windows)))
            elif do_ag_cfg and ag_geom_changed:
                new_max_win = default_alphagenome_max_windows(int(next_runner.seq_len))

            new_cond: int | None = None
            if cond is not None and rec["adapter"] == "cuthead" and hasattr(runner, "_with_cond"):
                cnames = rec.get("cond_names") or []
                if isinstance(cond, str) and cond in cnames:
                    cand_cond = cnames.index(cond)
                else:
                    cand_cond = int(cond)
                if cnames and not (0 <= cand_cond < len(cnames)):
                    raise ValueError(
                        f"cond={cond!r} is out of range for model '{alias}' (valid: 0..{len(cnames) - 1})."
                    )
                new_cond = cand_cond

            req_t: int | None = None
            req_g: int | None = None
            do_channel = (
                (track_idx is not None or group_idx is not None)
                and rec["adapter"] == "cherimoya"
                and hasattr(runner, "_with_channel")
            )
            if do_channel:
                req_t = rec["track_idx"] if track_idx is None else int(track_idx)
                req_g = rec.get("group_idx") if group_idx is None else int(group_idx)
                if req_t < 0:
                    raise ValueError(f"track_idx={req_t} must be >= 0.")
                if req_g is not None and req_g < 0:
                    raise ValueError(f"group_idx={req_g} must be >= 0.")

            # Build any replacement runner before mutating rec in place.
            if new_cond is not None and new_cond != getattr(next_runner, "cond", 0):
                next_runner = next_runner._with_cond(new_cond)
                next_runner.track_names = list(getattr(runner, "track_names", []))
            if do_channel:
                next_runner = next_runner._with_channel(req_t, req_g)
                next_runner.track_names = list(getattr(runner, "track_names", []))

            # Snapshot mutable state so failed vtrack rebinding rolls back cleanly.
            prev_rec = dict(rec)
            prev_runner_attrs = {
                k: getattr(runner, k)
                for k in ("rc_average", "batch_size", "stride")
                if hasattr(runner, k)
            }
            prev_vt_specs = {
                vt_name: dict(spec)
                for vt_name, spec in self._model_vtracks.items()
                if spec.get("model_alias") == alias
            }

            # Commit validated mutations.
            runner_changed = next_runner is not runner
            if runner_changed:
                rec["runner"] = next_runner
                rec["_runner_uid"] = self._next_runner_uid_locked()
                runner = next_runner
                if new_cond is not None:
                    rec["cond"] = int(getattr(runner, "cond", new_cond))
                if do_channel:
                    rec["track_idx"] = int(getattr(runner, "track_idx", req_t))
                    gval = getattr(runner, "group_idx", req_g)
                    rec["group_idx"] = int(gval) if gval is not None else None
                if do_ag_cfg:
                    ag_heads = inspect_alphagenome_heads(runner)
                    ag_hic_heads = inspect_alphagenome_hic_heads(runner)
                    mod_counts: dict[str, int] = {}
                    for h in ag_heads:
                        g = h["group"]
                        mod_counts[g] = mod_counts.get(g, 0) + 1
                    rec["organism"] = str(runner.organism)
                    rec["organism_index"] = int(runner.organism_index)
                    rec["resolution"] = int(runner.resolution)
                    rec["metadata_path"] = getattr(runner, "metadata_path", None)
                    rec["seq_len"] = int(runner.seq_len)
                    rec["bin_size"] = int(runner.bin_size)
                    rec["out_window"] = int(runner.out_window)
                    rec["out_span"] = int(runner.out_span)
                    rec["heads"] = ag_heads
                    rec["modality_counts"] = mod_counts
                    rec["supports_hic"] = bool(getattr(runner, "supports_contact_maps", False) and ag_hic_heads)
                    rec["hic_bin_size"] = 2048
                    rec["hic_heads"] = ag_hic_heads
                    rec["recommended_heads"] = recommended_heads_for(rec)
                    if ag_org_changed:
                        self._clear_alias_vtracks_locked(alias)

            rc_changed = False
            if rc_average is not None:
                rc_b = bool(rc_average)
                rc_changed = rc_b != bool(rec.get("rc_average", False))
                if hasattr(runner, "rc_average"):
                    runner.rc_average = rc_b
                rec["rc_average"] = rc_b

            if new_bs is not None:
                if hasattr(runner, "batch_size"):
                    runner.batch_size = new_bs
                rec["batch_size"] = new_bs

            if new_max_win is not None:
                rec["max_windows"] = new_max_win

            stride_changed = False
            if new_stride is not None:
                stride_changed = int(new_stride) != int(rec["stride"])
                if hasattr(runner, "stride"):
                    runner.stride = new_stride
                rec["stride"] = new_stride
                for spec in self._model_vtracks.values():
                    if spec.get("model_alias") == alias and spec.get("stride") is not None:
                        spec["stride"] = new_stride

            try:
                if not ag_org_changed:
                    self._reregister_alias_vtracks_locked(alias)
            except Exception:
                rec.clear()
                rec.update(prev_rec)
                orig_runner = prev_rec["runner"]
                for k, v in prev_runner_attrs.items():
                    try:
                        setattr(orig_runner, k, v)
                    except Exception:
                        pass
                for vt_name, prev_spec in prev_vt_specs.items():
                    self._model_vtracks[vt_name] = prev_spec
                try:
                    self._reregister_alias_vtracks_locked(alias)
                except Exception:
                    pass
                raise

            if rc_changed or runner_changed or stride_changed:
                _clear_gvtrack_cache_safe()
            # Settings changed: inference already planned with the old ones must be discarded.
            rec["_runner_uid"] = self._next_runner_uid_locked()
            self._drop_model_caches_locked(alias)
            return serialize_model_record(rec, self._model_vtracks, self.max_model_windows)

    def unload_model(self, alias: str) -> bool:
        with self._lock:
            rec = self._models.pop(alias, None)
            if rec is None:
                return False
            self._clear_alias_vtracks_locked(alias)
            self._drop_model_caches_locked(alias)
            _clear_gvtrack_cache_safe()
        del rec
        gc.collect()
        try:
            import torch

            if torch.cuda.is_available():
                torch.cuda.empty_cache()
            elif hasattr(torch, "mps") and hasattr(torch.backends, "mps") and torch.backends.mps.is_available():
                torch.mps.empty_cache()
        except Exception:
            pass
        return True

    def clear_model_cache(self, reset_stats: bool = False) -> dict[str, Any]:
        with self._infer_lock, self._lock:
            if hasattr(pm, "gvtrack_cache_clear"):
                pm.gvtrack_cache_clear()
            self._drop_model_caches_locked(None)
            for rec in self._models.values():
                if hasattr(rec["runner"], "clear_embedding_cache"):
                    rec["runner"].clear_embedding_cache()
                if reset_stats and hasattr(rec["runner"], "reset_stats"):
                    rec["runner"].reset_stats()
            return {"cleared": True, "models": self.list_models()}

    def _clear_vplot_2d_cache_locked(self, alias: str | None = None) -> None:
        if alias is None:
            self._vplot_2d_cache.clear()
            self._vplot_2d_cache_bytes = 0
            return
        for k in [key for key in self._vplot_2d_cache if key.alias == alias]:
            L, R, M = self._vplot_2d_cache.pop(k)
            self._vplot_2d_cache_bytes -= L.nbytes + R.nbytes + (M.nbytes if M is not None else 0)
        self._vplot_2d_cache_bytes = max(0, self._vplot_2d_cache_bytes)

    def _evict_vplot_2d_cache_edit_locked(self, edit_id: str) -> None:
        for k in [
            key
            for key in self._vplot_2d_cache
            if key.edit_sig is not None and key.edit_sig.edit_id == edit_id
        ]:
            L, R, M = self._vplot_2d_cache.pop(k)
            self._vplot_2d_cache_bytes -= L.nbytes + R.nbytes + (M.nbytes if M is not None else 0)
        self._vplot_2d_cache_bytes = max(0, self._vplot_2d_cache_bytes)

    def _clear_hic_cache_locked(self, alias: str | None = None) -> None:
        if alias is None:
            self._hic_cache.clear()
            self._hic_cache_bytes = 0
            return
        for k in [key for key in self._hic_cache if key.alias == alias]:
            arr = self._hic_cache.pop(k)
            self._hic_cache_bytes -= arr.nbytes
        self._hic_cache_bytes = max(0, self._hic_cache_bytes)

    def _evict_hic_cache_edit_locked(self, edit_id: str) -> None:
        for k in [
            key
            for key in self._hic_cache
            if key.edit_sig is not None and key.edit_sig.edit_id == edit_id
        ]:
            arr = self._hic_cache.pop(k)
            self._hic_cache_bytes -= arr.nbytes
        self._hic_cache_bytes = max(0, self._hic_cache_bytes)

    def register_model_vtrack(
        self,
        *,
        model_alias: str,
        head: str,
        name: str | None = None,
        func: str = "avg",
        stride: int | None = None,
        edit_id: str | None = None,
        anchor: str | None = None,
        sshift: int = 0,
        eshift: int = 0,
    ) -> dict[str, Any]:
        """Register a loaded model's head (optionally with an in-silico edit) as a pymisha vtrack."""
        if not pymisha_supports_models():
            raise RuntimeError(
                f"Model virtual tracks require pymisha >= 0.31.0 (installed: {getattr(pm, '__version__', 'unknown')})."
            )
        func_l = "avg" if str(func or "avg").strip().lower() == "mean" else str(func or "avg").strip().lower()
        if func_l == "stdev":
            func_l = "stddev"
        if func_l not in MODEL_VTRACK_FUNCS:
            raise ValueError(
                f"Unsupported model vtrack func '{func}'; expected one of {', '.join(MODEL_VTRACK_FUNCS)}."
            )

        with self._lock:
            rec = self._models.get(model_alias)
            if rec is None:
                raise ValueError(f"Model not found: {model_alias}")
            head_meta = next((h for h in rec["heads"] if h["name"] == head), None)
            if head_meta is None:
                avail = [h["name"] for h in rec["heads"][:15]]
                raise ValueError(f"Unknown head '{head}' for model '{model_alias}' (e.g. {', '.join(avail)}).")
            if head_meta.get("disabled_reason"):
                raise ValueError(f"Head '{head}' is disabled: {head_meta['disabled_reason']}")
            if head_meta.get("scalar") and func_l == "sum":
                raise ValueError(f"Scalar head '{head}' cannot use func='sum'; use 'avg'.")

            vt_name = (name or default_model_vtrack_name(model_alias, head, edit_id)).strip()
            if not re.match(r"^[A-Za-z_][A-Za-z0-9_]*(?:\.[A-Za-z0-9_]+)*$", vt_name):
                raise ValueError(f"Invalid virtual track name '{vt_name}'.")
            if vt_name.startswith("_mb_"):
                raise ValueError("Names starting with '_mb_' are reserved for internal browser vtracks.")
            if pm.gtrack_exists(vt_name) or pm.gintervals_exists(vt_name):
                raise ValueError(f"Name '{vt_name}' collides with an existing DB track or interval set.")
            if vt_name in self._user_vtracks:
                raise ValueError(f"Name '{vt_name}' collides with an existing regular virtual track.")

            eff_stride = int(stride) if stride is not None else int(rec["stride"])
            if eff_stride <= 0 or eff_stride > rec["out_span"] or eff_stride % rec["bin_size"] != 0:
                raise ValueError(
                    f"stride={eff_stride} must be a positive multiple of bin_size={rec['bin_size']} "
                    f"and <= output span ({rec['out_span']} bp)."
                )

            eff_anchor = anchor
            if edit_id is not None:
                ed = self._seq_edits.get(edit_id)
                if ed is None:
                    raise ValueError(f"Unknown sequence edit '{edit_id}'.")
                if eff_anchor is None:
                    eff_anchor = ed["anchor"]

            overwriting = vt_name in self._model_vtracks
            self._bind_model_vtrack_locked(
                vt_name=vt_name,
                rec=rec,
                head=head,
                func=func_l,
                stride=eff_stride,
                edit_id=edit_id,
                anchor=eff_anchor,
                sshift=int(sshift or 0),
                eshift=int(eshift or 0),
            )
            if overwriting:
                _clear_gvtrack_cache_safe()
            spec = {
                "name": vt_name,
                "kind": "model",
                "model_alias": model_alias,
                "head": head,
                "func": func_l,
                "stride": eff_stride,
                "edit_id": edit_id,
                "anchor": eff_anchor if edit_id is not None else None,
                "sshift": int(sshift or 0),
                "eshift": int(eshift or 0),
                "dna_only": bool(head_meta.get("dna_only", False)),
                "scalar": bool(head_meta.get("scalar", False)),
            }
            self._model_vtracks[vt_name] = spec
            return dict(spec)

    def _edit_shifts_coordinates_locked(self, edit_id: str, chrom: str) -> bool:
        """True if an anchored edit changes the length of ``chrom``, so ref and alt may not align."""
        edit_rec = self._seq_edits.get(edit_id)
        return (
            edit_rec is not None
            and edit_rec.get("anchor") is not None
            and any(
                op.get("chrom") == chrom and int(op.get("length_delta", 0)) != 0
                for op in edit_rec.get("ops", ())
            )
        )

    def create_seq_edit(
        self,
        *,
        ops: list[dict[str, Any]],
        name: str | None = None,
        anchor: str | None = "center",
        edit_id: str | None = None,
    ) -> dict[str, Any]:
        """Create (or update) a named in-silico genomic edit set for model/sequence vtracks."""
        with self._lock:
            if edit_id:
                eid = sanitize_alias(edit_id, fallback="ed")
            else:
                self._edit_seq_counter += 1
                eid = f"ed{self._edit_seq_counter}"
                while eid in self._seq_edits:
                    self._edit_seq_counter += 1
                    eid = f"ed{self._edit_seq_counter}"

            rec = build_sequence_edit(
                edit_id=eid,
                name=name or eid,
                ops=ops,
                anchor=anchor,
                resolve_chrom_fn=self.resolve_chrom,
                chrom_sizes=self.chrom_sizes,
            )
            prev_rec = self._seq_edits.get(eid)
            self._seq_edits[eid] = rec

            if prev_rec is not None:
                # Re-bind any model vtracks that reference this edit; roll back on failure.
                ref_vts = [
                    (vt_name, spec, dict(spec))
                    for vt_name, spec in list(self._model_vtracks.items())
                    if spec.get("edit_id") == eid and spec["model_alias"] in self._models
                ]
                rebound: list[tuple[str, dict[str, Any], dict[str, Any]]] = []
                try:
                    for vt_name, spec, prev_spec in ref_vts:
                        next_anchor = (
                            rec["anchor"]
                            if prev_spec.get("anchor") == prev_rec["anchor"]
                            else prev_spec.get("anchor")
                        )
                        self._bind_model_vtrack_locked(
                            vt_name=vt_name,
                            rec=self._models[spec["model_alias"]],
                            head=spec["head"],
                            func=spec["func"],
                            stride=spec.get("stride"),
                            edit_id=eid,
                            anchor=next_anchor,
                            sshift=int(spec.get("sshift", 0)),
                            eshift=int(spec.get("eshift", 0)),
                        )
                        spec["anchor"] = next_anchor
                        rebound.append((vt_name, spec, prev_spec))
                except Exception:
                    self._seq_edits[eid] = prev_rec
                    for vt_name, spec, prev_spec in rebound:
                        spec["anchor"] = prev_spec["anchor"]
                        try:
                            self._bind_model_vtrack_locked(
                                vt_name=vt_name,
                                rec=self._models[prev_spec["model_alias"]],
                                head=prev_spec["head"],
                                func=prev_spec["func"],
                                stride=prev_spec.get("stride"),
                                edit_id=eid,
                                anchor=prev_spec["anchor"],
                                sshift=int(prev_spec.get("sshift", 0)),
                                eshift=int(prev_spec.get("eshift", 0)),
                            )
                        except Exception:
                            pass
                    raise
                self._evict_vplot_2d_cache_edit_locked(eid)
                self._evict_hic_cache_edit_locked(eid)
                _clear_gvtrack_cache_safe()
            return serialize_sequence_edit(rec)

    def delete_seq_edit(self, edit_id: str) -> bool:
        with self._lock:
            if edit_id not in self._seq_edits:
                return False
            for vt_name in [k for k, v in self._model_vtracks.items() if v.get("edit_id") == edit_id]:
                try:
                    pm.gvtrack_rm(vt_name)
                except Exception:
                    pass
                del self._model_vtracks[vt_name]
            del self._seq_edits[edit_id]
            self._evict_vplot_2d_cache_edit_locked(edit_id)
            self._evict_hic_cache_edit_locked(edit_id)
            _clear_gvtrack_cache_safe()
            return True
