"""CLI entry point for launching misha-browser."""

from __future__ import annotations

import argparse
import sys
import threading
import time
import webbrowser
from pathlib import Path

import uvicorn

from .models import (
    DEFAULT_MAX_MODEL_WINDOWS,
    DEFAULT_MODEL_BATCH_SIZE,
    load_model_from_python_spec,
    parse_cli_alias_path,
)
from .server import DEFAULT_ALLOWED_HOSTS, create_app
from .yaml_interop import resolve_yaml_misha_root

LOOPBACK_HOSTS = {"127.0.0.1", "localhost", "::1"}


def parse_args(argv: list[str] | None = None) -> argparse.Namespace:
    parser = argparse.ArgumentParser(
        prog="misha-browser",
        description="Launch an IGV-style genome browser connected to a pymisha DB.",
    )
    parser.add_argument(
        "--db",
        default=None,
        help="Path to the misha database root directory (default: ./db, or misha_root from --config)",
    )
    parser.add_argument(
        "--config",
        default=None,
        metavar="YAML_PATH",
        help="Optional tanaylab/misha.browser YAML config file to load on startup",
    )
    parser.add_argument(
        "--profile",
        default=None,
        help="Optional profile name to select inside --config YAML (e.g. local, server)",
    )
    parser.add_argument(
        "--dataset",
        action="append",
        default=[],
        help="Optional extra misha dataset directory (repeatable)",
    )
    parser.add_argument(
        "--host",
        default="127.0.0.1",
        help="Bind host (default: 127.0.0.1)",
    )
    parser.add_argument(
        "--port",
        type=int,
        default=8765,
        help="Bind port (default: 8765)",
    )
    parser.add_argument(
        "--allowed-host",
        action="append",
        default=[],
        metavar="HOSTNAME",
        help=(
            "Extra Host header value to accept, e.g. the machine's name or IP when "
            "binding to a non-loopback address (repeatable; '*' accepts any host)"
        ),
    )
    parser.add_argument(
        "--no-open",
        action="store_true",
        help="Do not automatically open the browser tab",
    )
    ml_grp = parser.add_argument_group("ML model virtual tracks (pymisha >= 0.31 + pymisha_nn)")
    ml_grp.add_argument(
        "--cuthead",
        action="append",
        default=[],
        metavar="[ALIAS=]PATH",
        help="Load a CutHeadV4 .best.pt checkpoint or run directory (repeatable)",
    )
    ml_grp.add_argument(
        "--cuthead-runs",
        action="append",
        default=[],
        metavar="RUN_ROOT_DIR",
        help="Discover and load all CutHeadV4 run subdirectories under a parent directory (repeatable)",
    )
    ml_grp.add_argument(
        "--cherimoya",
        action="append",
        default=[],
        metavar="[ALIAS=]PATH",
        help="Load a Cherimoya .torch checkpoint (repeatable)",
    )
    ml_grp.add_argument(
        "--model-loader",
        action="append",
        default=[],
        metavar="[ALIAS=]FILE_OR_MOD:FN",
        help="Load a custom pymisha model / ModelRunner via Python factory (CLI-only, repeatable)",
    )
    ml_grp.add_argument(
        "--pymisha-nn-dir",
        default=None,
        metavar="DIR",
        help="Path to a local pymisha_nn checkout if not pip-installed",
    )
    ml_grp.add_argument(
        "--cuthead-dir",
        default=None,
        metavar="DIR",
        help="Path to the vplot2d directory containing cuthead_v4.py",
    )
    ml_grp.add_argument(
        "--models-root",
        default=None,
        metavar="DIR",
        help="Allowlisted root directory for runtime checkpoint loading from the browser UI",
    )
    ml_grp.add_argument(
        "--allow-model-load",
        action="store_true",
        help="Allow loading checkpoints from the browser UI even when binding to a non-loopback host",
    )
    ml_grp.add_argument(
        "--allow-unsafe-pickle",
        action="store_true",
        help="Allow loading legacy pickled Cherimoya 0.2.0 .torch checkpoints",
    )
    ml_grp.add_argument(
        "--device",
        default="auto",
        help="Torch device for ML models: auto (cuda -> mps -> cpu), cuda, mps, or cpu",
    )
    ml_grp.add_argument(
        "--amp",
        default="auto",
        help="AMP precision on CUDA: auto (bf16/fp16), bf16, fp16, or none",
    )
    ml_grp.add_argument(
        "--model-batch-size",
        type=int,
        default=DEFAULT_MODEL_BATCH_SIZE,
        help=f"Batch size for live browser inference (default: {DEFAULT_MODEL_BATCH_SIZE})",
    )
    ml_grp.add_argument(
        "--model-max-windows",
        type=int,
        default=DEFAULT_MAX_MODEL_WINDOWS,
        help=f"Max model windows per viewport query before prompting to zoom in (default: {DEFAULT_MAX_MODEL_WINDOWS})",
    )
    ml_grp.add_argument(
        "--no-rc-average",
        action="store_true",
        help="Disable reverse-complement averaging on CLI-loaded models",
    )

    frag_grp = parser.add_argument_group("2D fragment plots (pyvplot .frags.npz)")
    frag_grp.add_argument(
        "--frags",
        action="append",
        default=[],
        metavar="[ALIAS=]PATH",
        help="Load a pyvplot FragmentStore .frags.npz file (repeatable)",
    )
    frag_grp.add_argument(
        "--frags-dir",
        action="append",
        default=[],
        metavar="DIR",
        help="Discover and load all .frags.npz files in a directory (repeatable)",
    )
    frag_grp.add_argument(
        "--frags-root",
        default=None,
        metavar="DIR",
        help="Allowlisted root directory for loading .frags.npz files from the UI (defaults to --models-root)",
    )

    db_grp = parser.add_argument_group("Runtime DB switching & dataset mounting")
    db_grp.add_argument(
        "--db-root",
        default=None,
        metavar="DIR",
        help="Allowlisted root directory for runtime DB switching and dataset mounting from the UI",
    )
    db_grp.add_argument(
        "--allow-db-switch",
        action="store_true",
        help="Allow switching root DB or mounting datasets from the browser UI even when binding to a non-loopback host",
    )
    return parser.parse_args(argv)


def main(argv: list[str] | None = None) -> None:
    args = parse_args(argv)
    config_path: Path | None = None
    if args.config:
        config_path = Path(args.config).expanduser().resolve()
        if not config_path.exists():
            print(f"Error: YAML config file not found: {config_path}", file=sys.stderr)
            sys.exit(1)

    raw_db = args.db
    if raw_db is None and config_path is not None:
        raw_db = resolve_yaml_misha_root(config_path, profile=args.profile)
    if raw_db is None:
        raw_db = "db"

    db_path = Path(raw_db).expanduser().resolve()
    if not db_path.exists():
        print(f"Error: Misha DB directory not found: {db_path}", file=sys.stderr)
        sys.exit(1)

    allowed_hosts = DEFAULT_ALLOWED_HOSTS + list(args.allowed_host)
    if args.host not in LOOPBACK_HOSTS:
        print(
            f"WARNING: binding to {args.host} exposes this browser, and read access to every "
            "track in the DB, to other machines on the network. There is no authentication.",
            file=sys.stderr,
        )
        if args.host in ("0.0.0.0", "::"):
            if not args.allowed_host:
                print(
                    "WARNING: no --allowed-host given; requests are only accepted with a localhost "
                    "Host header. Pass --allowed-host <name-or-ip> (or '*') for remote access.",
                    file=sys.stderr,
                )
        else:
            allowed_hosts.append(args.host)
            if ":" in args.host and not args.host.startswith("["):
                allowed_hosts.append(f"[{args.host}]")

    is_loopback = args.host in LOOPBACK_HOSTS
    allow_runtime_model_load = (
        is_loopback
        or bool(args.allow_model_load)
        or bool(args.models_root)
    )
    allow_runtime_frag_load = (
        is_loopback
        or bool(args.allow_model_load)
        or bool(args.frags_root)
        or bool(args.models_root)
    )
    allow_runtime_db_switch = (
        is_loopback
        or bool(args.allow_db_switch)
        or bool(args.db_root)
    )
    db_root = args.db_root
    if not is_loopback and args.allow_db_switch and not args.db_root:
        print(
            "WARNING: --allow-db-switch without --db-root allows browsing/switching to "
            "any Misha DB readable on disk.",
            file=sys.stderr,
        )

    initial_model_specs: list[dict] = []
    rc_avg = not bool(args.no_rc_average)
    for raw_spec in args.cuthead:
        alias, path_str = parse_cli_alias_path(raw_spec)
        initial_model_specs.append(
            {"adapter": "cuthead", "path": path_str, "alias": alias, "rc_average": rc_avg}
        )
    for run_root in args.cuthead_runs:
        initial_model_specs.append(
            {"adapter": "cuthead_runs", "path": run_root, "rc_average": rc_avg}
        )
    for raw_spec in args.cherimoya:
        alias, path_str = parse_cli_alias_path(raw_spec)
        initial_model_specs.append(
            {"adapter": "cherimoya", "path": path_str, "alias": alias, "rc_average": rc_avg}
        )

    initial_models: dict = {}
    for loader_spec in args.model_loader:
        alias, obj = load_model_from_python_spec(loader_spec)
        initial_models[alias or f"model_{len(initial_models) + 1}"] = obj

    initial_frag_stores: list[tuple[str | None, str]] = []
    for raw_spec in args.frags:
        alias, path_str = parse_cli_alias_path(raw_spec)
        initial_frag_stores.append((alias, path_str))
    for fdir in args.frags_dir:
        initial_frag_stores.append((None, fdir))

    print(f"Connecting to Misha DB: {db_path}")
    if config_path is not None:
        print(f"Loading misha.browser YAML config: {config_path}")
    if initial_model_specs or initial_models:
        print(
            f"Loading {len(initial_model_specs) + len(initial_models)} ML model source(s) "
            f"(device={args.device}, amp={args.amp}, batch_size={args.model_batch_size})..."
        )
    if initial_frag_stores:
        print(f"Loading {len(initial_frag_stores)} 2D fragment store source(s)...")
    app = create_app(
        db_path=db_path,
        datasets=args.dataset,
        allowed_hosts=allowed_hosts,
        initial_config=config_path,
        pymisha_nn_dir=args.pymisha_nn_dir,
        cuthead_pkg_dir=args.cuthead_dir,
        allow_runtime_model_load=allow_runtime_model_load,
        allow_runtime_frag_load=allow_runtime_frag_load,
        models_root=args.models_root,
        max_model_windows=args.model_max_windows,
        default_model_batch_size=args.model_batch_size,
        default_model_device=args.device,
        default_model_amp=args.amp,
        allow_unsafe_pickle=args.allow_unsafe_pickle,
        initial_models=initial_models or None,
        initial_model_specs=initial_model_specs or None,
        frags_root=args.frags_root,
        initial_frag_stores=initial_frag_stores or None,
        allow_runtime_db_switch=allow_runtime_db_switch,
        db_root=db_root,
    )
    # A wildcard bind address is not a usable Host header; open the loopback URL instead.
    open_host = "127.0.0.1" if args.host in ("0.0.0.0", "::") else args.host
    if ":" in open_host:  # IPv6 literal
        open_host = f"[{open_host}]"
    url = f"http://{open_host}:{args.port}"
    print(f"Misha Genome Browser running at {url}")

    if not args.no_open:
        def _open() -> None:
            time.sleep(0.8)
            webbrowser.open(url)
        threading.Thread(target=_open, daemon=True).start()

    uvicorn.run(app, host=args.host, port=args.port, log_level="info")


if __name__ == "__main__":
    main()
