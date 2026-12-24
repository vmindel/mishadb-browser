"""CLI entry point for launching misha-browser."""

from __future__ import annotations

import argparse
import ipaddress
import os
import re
import secrets
import sys
import threading
import time
import webbrowser
from pathlib import Path

import uvicorn
import yaml

from .engine import DEFAULT_HEAVY_QUERY_TIMEOUT
from .models import (
    DEFAULT_MAX_MODEL_WINDOWS,
    DEFAULT_MODEL_BATCH_SIZE,
    load_model_from_python_spec,
    parse_cli_alias_path,
)
from .server import ModelStartupError, create_app, is_valid_auth_token
from .yaml_interop import resolve_yaml_misha_root

LOOPBACK_HOSTS = {"127.0.0.1", "localhost", "::1"}
WILDCARD_HOSTS = {"0.0.0.0", "::", "::0", "0:0:0:0:0:0:0:0"}
# Production CLI launches do not accept FastAPI TestClient's synthetic "testserver" Host.
CLI_DEFAULT_ALLOWED_HOSTS = ["localhost", "127.0.0.1", "::1", "[::1]"]
_DEVICE_RE = re.compile(r"^(?:auto|cpu|mps|cuda(?::\d+)?)$")
_VALID_AMPS = frozenset({"auto", "bf16", "fp16", "none"})


def _unwrap_ipv6(host: str) -> str:
    raw = host.strip()
    if raw.startswith("[") and raw.endswith("]"):
        return raw[1:-1]
    return raw


def _is_wildcard_host(host: str) -> bool:
    bare = _unwrap_ipv6(host).lower()
    if bare in WILDCARD_HOSTS:
        return True
    try:
        return ipaddress.ip_address(bare).is_unspecified
    except ValueError:
        return False


def _validate_ag_window(raw: str) -> int:
    try:
        win = int(raw)
    except ValueError as exc:
        raise argparse.ArgumentTypeError(
            f"Invalid --ag-window '{raw}': must be an integer >= 2048 and a multiple of 2048."
        ) from exc
    if win < 2048 or win % 2048 != 0:
        raise argparse.ArgumentTypeError(
            f"Invalid --ag-window {win}: must be >= 2048 and a multiple of 2048."
        )
    return win


def _validate_port(raw: str) -> int:
    try:
        port = int(raw)
    except ValueError as exc:
        raise argparse.ArgumentTypeError(f"Invalid port '{raw}': must be an integer 1..65535.") from exc
    if not (1 <= port <= 65535):
        raise argparse.ArgumentTypeError(f"Invalid port {port}: must be between 1 and 65535.")
    return port


def _validate_device(raw: str) -> str:
    dev = raw.strip().lower()
    if not _DEVICE_RE.match(dev):
        raise argparse.ArgumentTypeError(
            f"Invalid --device '{raw}': expected auto, cpu, mps, cuda, or cuda:<n>."
        )
    return dev


def _validate_amp(raw: str) -> str:
    amp = raw.strip().lower()
    if amp not in _VALID_AMPS:
        raise argparse.ArgumentTypeError(
            f"Invalid --amp '{raw}': expected one of auto, bf16, fp16, none."
        )
    return amp


def _validate_batch_size(raw: str) -> int:
    try:
        bs = int(raw)
    except ValueError as exc:
        raise argparse.ArgumentTypeError(f"Invalid --model-batch-size '{raw}': must be 1..1024.") from exc
    if not (1 <= bs <= 1024):
        raise argparse.ArgumentTypeError(
            f"Invalid --model-batch-size {bs}: must be between 1 and 1024."
        )
    return bs


def _validate_max_windows(raw: str) -> int:
    try:
        mw = int(raw)
    except ValueError as exc:
        raise argparse.ArgumentTypeError(f"Invalid --model-max-windows '{raw}': must be 1..4096.") from exc
    if not (1 <= mw <= 4096):
        raise argparse.ArgumentTypeError(
            f"Invalid --model-max-windows {mw}: must be between 1 and 4096."
        )
    return mw


def _validate_heavy_query_timeout(raw: str) -> float:
    try:
        seconds = float(raw)
    except ValueError as exc:
        raise argparse.ArgumentTypeError(
            f"Invalid --heavy-query-timeout '{raw}': must be a number of seconds."
        ) from exc
    # The chained comparison also rejects nan and inf; the upper bound is what a lock wait accepts.
    if not (0 <= seconds <= threading.TIMEOUT_MAX):
        raise argparse.ArgumentTypeError(
            f"Invalid --heavy-query-timeout '{raw}': must be a positive number of seconds, or 0 for no limit."
        )
    return seconds


def _validate_allowed_host(pattern: str) -> str:
    p = pattern.strip()
    if not p or any(c.isspace() for c in p):
        raise ValueError(f"Invalid --allowed-host '{pattern}': must not be empty or contain whitespace.")
    if "/" in p or "?" in p or "#" in p or "@" in p:
        raise ValueError(f"Invalid --allowed-host '{pattern}': pass a bare hostname or IP without scheme/path.")
    if p.startswith("["):
        if not p.endswith("]") or "*" in p:
            raise ValueError(
                f"Invalid --allowed-host '{pattern}': bracketed IPv6 literal must not include a port or wildcard."
            )
        try:
            ipaddress.IPv6Address(p[1:-1])
        except ValueError as exc:
            raise ValueError(f"Invalid --allowed-host '{pattern}': malformed IPv6 literal.") from exc
        return p
    if ":" in p:
        try:
            ipaddress.IPv6Address(p)
        except ValueError as exc:
            raise ValueError(
                f"Invalid --allowed-host '{pattern}': do not include ':port' (TrustedHostMiddleware matches host only)."
            ) from exc
        return p
    if "*" in p[1:] or (p.startswith("*") and p != "*" and (not p.startswith("*.") or not p[2:].strip("."))):
        raise ValueError(
            f"Invalid --allowed-host '{pattern}': wildcard must be '*' or a leading '*.example.com' prefix."
        )
    return p


def _resolve_auth_token(args: argparse.Namespace, *, is_loopback: bool) -> str | None:
    """--no-token > --token > $MISHA_BROWSER_TOKEN > auto-generated (non-loopback binds only)."""
    if args.no_token:
        return None
    token = args.token
    if token is None:
        token = os.environ.get("MISHA_BROWSER_TOKEN") or None
    if token is None:
        return None if is_loopback else secrets.token_urlsafe(24)
    if not is_valid_auth_token(token):
        print(
            "Error: --token / MISHA_BROWSER_TOKEN must be non-empty and use only A-Z a-z 0-9 . _ ~ -",
            file=sys.stderr,
        )
        sys.exit(1)
    return token


def _has_display() -> bool:
    """False only on a Unix session with nothing to open a browser on."""
    if sys.platform == "darwin" or sys.platform.startswith(("win", "cygwin")):
        return True
    # $BROWSER covers remote-IDE sessions that forward URLs without an X display.
    return any(os.environ.get(v) for v in ("DISPLAY", "WAYLAND_DISPLAY", "BROWSER"))


def _exit_model_error(message: str) -> None:
    print(f"Error: {message}\n(re-run with --debug for the full traceback)", file=sys.stderr)
    sys.exit(1)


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
        type=_validate_port,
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
    auth_grp = parser.add_mutually_exclusive_group()
    auth_grp.add_argument(
        "--token",
        default=None,
        help=(
            "Access token required by every request (or set MISHA_BROWSER_TOKEN, which is not "
            "visible in 'ps'). Auto-generated when binding to a non-loopback address"
        ),
    )
    auth_grp.add_argument(
        "--no-token",
        action="store_true",
        help="Disable token authentication, even on a non-loopback bind",
    )
    parser.add_argument(
        "--debug",
        action="store_true",
        help="Show the full traceback when a model fails to load at startup",
    )
    parser.add_argument(
        "--heavy-query-timeout",
        type=_validate_heavy_query_timeout,
        default=DEFAULT_HEAVY_QUERY_TIMEOUT,
        metavar="SECONDS",
        help=(
            "Time limit for one genome-wide job (gscreen / quantiles); a longer job is stopped "
            f"(default: {DEFAULT_HEAVY_QUERY_TIMEOUT:g}; 0 = no limit)"
        ),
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
        "--alphagenome",
        action="append",
        default=[],
        metavar="[ALIAS=]PATH",
        help="Load an AlphaGenome .safetensors/.pth weights file or directory (repeatable)",
    )
    ml_grp.add_argument(
        "--ag-organism",
        default="auto",
        choices=("auto", "mouse", "human"),
        help="Organism for --alphagenome models: auto (from DB genome), mouse, or human (default: auto)",
    )
    ml_grp.add_argument(
        "--ag-window",
        type=_validate_ag_window,
        default=131_072,
        help="Input context window in bp for --alphagenome (multiple of 2048; default: 131072)",
    )
    ml_grp.add_argument(
        "--ag-resolution",
        type=int,
        default=1,
        choices=(1, 128),
        help="Output bin resolution in bp for --alphagenome: 1 (all 1D tracks) or 128 (fast, skips decoder)",
    )
    ml_grp.add_argument(
        "--ag-metadata",
        default=None,
        metavar="PATH",
        help="Optional track_metadata_{mouse,human}.parquet path for --alphagenome (auto-detected if omitted)",
    )
    ml_grp.add_argument(
        "--ag-rc-average",
        action="store_true",
        help="Enable reverse-complement averaging on --alphagenome models (default: off for interactive speed)",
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
        help=(
            "Allow loading legacy pickled Cherimoya 0.2.0 .torch checkpoints passed via "
            "--cherimoya at CLI startup (not inherited by runtime HTTP loads)"
        ),
    )
    ml_grp.add_argument(
        "--device",
        type=_validate_device,
        default="auto",
        help="Torch device for ML models: auto (cuda -> mps -> cpu), cuda, cuda:<n>, mps, or cpu",
    )
    ml_grp.add_argument(
        "--amp",
        type=_validate_amp,
        default="auto",
        help="AMP precision on CUDA: auto (bf16/fp16), bf16, fp16, or none",
    )
    ml_grp.add_argument(
        "--model-batch-size",
        type=_validate_batch_size,
        default=DEFAULT_MODEL_BATCH_SIZE,
        help=f"Batch size for live browser inference (default: {DEFAULT_MODEL_BATCH_SIZE})",
    )
    ml_grp.add_argument(
        "--model-max-windows",
        type=_validate_max_windows,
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
        help=(
            "Allowlisted root directory for loading .frags.npz files from the UI "
            "(defaults to --models-root; --allow-model-load also enables runtime fragment loading)"
        ),
    )

    motif_grp = parser.add_argument_group("Motif scanning (moodspy)")
    motif_grp.add_argument(
        "--motifs",
        action="append",
        default=[],
        metavar="[ALIAS=]PATH",
        help=(
            "Load an external PWM/motif file (JASPAR, MEME, HOMER, HOCOMOCO, TRANSFAC, PFM, .gz) "
            "or directory of motif files for moodspy region scanning (repeatable)"
        ),
    )
    motif_grp.add_argument(
        "--motifs-root",
        default=None,
        metavar="DIR",
        help=(
            "Allowlisted root directory for loading server-side motif files from the UI "
            "(defaults to --models-root; enables runtime server motif file loading on non-loopback hosts confined to DIR)"
        ),
    )
    motif_grp.add_argument(
        "--moodspy-dir",
        default=None,
        metavar="DIR",
        help="Optional path to a local moodspy checkout if not pip-installed (env: MOODSPY_DIR)",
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
        try:
            raw_db = resolve_yaml_misha_root(config_path, profile=args.profile)
        except (ValueError, yaml.YAMLError, OSError) as exc:
            print(f"Error: {exc}", file=sys.stderr)
            sys.exit(1)
    if raw_db is None:
        raw_db = "db"

    db_path = Path(raw_db).expanduser().resolve()
    if not db_path.is_dir():
        print(f"Error: Misha DB directory not found or not a directory: {db_path}", file=sys.stderr)
        sys.exit(1)

    validated_extra_hosts: list[str] = []
    for raw_allowed in args.allowed_host:
        try:
            validated = _validate_allowed_host(raw_allowed)
        except ValueError as exc:
            print(f"Error: {exc}", file=sys.stderr)
            sys.exit(1)
        if validated.startswith("[") and validated.endswith("]"):
            bare = validated[1:-1]
            for h in (bare, validated):
                if h not in validated_extra_hosts:
                    validated_extra_hosts.append(h)
        elif ":" in validated:
            for h in (validated, f"[{validated}]"):
                if h not in validated_extra_hosts:
                    validated_extra_hosts.append(h)
        elif validated not in validated_extra_hosts:
            validated_extra_hosts.append(validated)

    raw_host = args.host.strip()
    bare_host = _unwrap_ipv6(raw_host)
    is_loopback = bare_host.lower() in LOOPBACK_HOSTS
    is_wildcard = _is_wildcard_host(bare_host)

    auth_token = _resolve_auth_token(args, is_loopback=is_loopback)

    allowed_hosts = CLI_DEFAULT_ALLOWED_HOSTS + validated_extra_hosts
    if not is_loopback:
        if auth_token is None:
            print(
                f"WARNING: --no-token with a bind to {raw_host}: there is NO authentication. Anyone "
                f"who can reach port {args.port} gets read access to every track in the DB (the "
                "Host header check does not stop them, since a client can send any Host).",
                file=sys.stderr,
            )
        else:
            print(
                f"WARNING: binding to {raw_host} exposes this browser to other machines on the "
                "network. Access requires the token in the URL below; traffic is unencrypted HTTP.",
                file=sys.stderr,
            )
        if is_wildcard:
            if not validated_extra_hosts:
                print(
                    "WARNING: no --allowed-host given; requests are only accepted with a localhost "
                    "Host header. Pass --allowed-host <name-or-ip> (or '*') for remote access.",
                    file=sys.stderr,
                )
        else:
            if bare_host not in allowed_hosts:
                allowed_hosts.append(bare_host)
            if ":" in bare_host and f"[{bare_host}]" not in allowed_hosts:
                allowed_hosts.append(f"[{bare_host}]")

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
    allow_runtime_motifs_load = (
        is_loopback
        or bool(args.allow_model_load)
        or (args.motifs_root is not None)
        or (args.models_root is not None)
    )
    motifs_root = args.motifs_root or args.models_root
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
    if not is_loopback and args.allow_model_load and not args.models_root:
        print(
            "WARNING: --allow-model-load without --models-root allows loading ML checkpoints "
            "from any path readable on disk.",
            file=sys.stderr,
        )
    if not is_loopback and args.allow_model_load and not args.frags_root and not args.models_root:
        print(
            "WARNING: --allow-model-load without --frags-root (or --models-root) also allows "
            "loading .frags.npz fragment stores from any path readable on disk.",
            file=sys.stderr,
        )
    if not is_loopback and allow_runtime_motifs_load and motifs_root is None:
        print(
            "WARNING: --allow-model-load without --motifs-root (or --models-root) also allows "
            "loading motif files from any path readable on disk.",
            file=sys.stderr,
        )
    if not is_loopback and args.allow_unsafe_pickle:
        print(
            "WARNING: --allow-unsafe-pickle enables arbitrary pickle deserialization for "
            "--cherimoya checkpoints loaded at CLI startup (scoped to CLI startup only; "
            "runtime HTTP /api/models/load requests remain blocked from unsafe pickle).",
            file=sys.stderr,
        )

    initial_model_specs: list[dict] = []
    seen_model_aliases: set[str] = set()

    def _record_model_alias(alias: str | None, flag: str) -> None:
        if alias is None:
            return
        if alias in seen_model_aliases:
            print(
                f"Error: duplicate model alias '{alias}' (from {flag}). "
                "Provide a unique ALIAS=PATH for each model.",
                file=sys.stderr,
            )
            sys.exit(1)
        seen_model_aliases.add(alias)

    rc_avg = not bool(args.no_rc_average)
    for raw_spec in args.cuthead:
        alias, path_str = parse_cli_alias_path(raw_spec)
        _record_model_alias(alias, "--cuthead")
        initial_model_specs.append(
            {"adapter": "cuthead", "path": path_str, "alias": alias, "rc_average": rc_avg}
        )
    for run_root in args.cuthead_runs:
        initial_model_specs.append(
            {"adapter": "cuthead_runs", "path": run_root, "rc_average": rc_avg}
        )
    for raw_spec in args.cherimoya:
        alias, path_str = parse_cli_alias_path(raw_spec)
        _record_model_alias(alias, "--cherimoya")
        initial_model_specs.append(
            {
                "adapter": "cherimoya",
                "path": path_str,
                "alias": alias,
                "rc_average": rc_avg,
                "allow_unsafe_pickle": bool(args.allow_unsafe_pickle),
            }
        )
    for raw_spec in args.alphagenome:
        alias, path_str = parse_cli_alias_path(raw_spec)
        _record_model_alias(alias, "--alphagenome")
        initial_model_specs.append(
            {
                "adapter": "alphagenome",
                "path": path_str,
                "alias": alias,
                "organism": args.ag_organism,
                "in_window": int(args.ag_window),
                "resolution": int(args.ag_resolution),
                "metadata_path": args.ag_metadata,
                "rc_average": bool(args.ag_rc_average),
            }
        )

    initial_models: dict = {}
    for idx, loader_spec in enumerate(args.model_loader, start=1):
        try:
            alias, obj = load_model_from_python_spec(loader_spec)
        except Exception as exc:
            if args.debug:
                raise
            _exit_model_error(
                f"Failed to load --model-loader '{loader_spec}': {type(exc).__name__}: {exc}"
            )
        resolved_alias = alias or f"model_{idx}"
        if resolved_alias in initial_models or resolved_alias in seen_model_aliases:
            print(
                f"Error: duplicate --model-loader alias '{resolved_alias}'. "
                "Provide a unique ALIAS=FILE_OR_MOD:FN for each loader.",
                file=sys.stderr,
            )
            sys.exit(1)
        seen_model_aliases.add(resolved_alias)
        initial_models[resolved_alias] = obj

    initial_frag_stores: list[tuple[str | None, str]] = []
    for raw_spec in args.frags:
        alias, path_str = parse_cli_alias_path(raw_spec)
        initial_frag_stores.append((alias, path_str))
    for fdir in args.frags_dir:
        initial_frag_stores.append((None, fdir))

    initial_motif_collections: list[tuple[str | None, str]] = []
    for raw_spec in args.motifs:
        alias, path_str = parse_cli_alias_path(raw_spec)
        initial_motif_collections.append((alias, path_str))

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
    if initial_motif_collections:
        print(f"Loading {len(initial_motif_collections)} motif collection source(s)...")
    try:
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
            # Never inherit CLI --allow-unsafe-pickle into runtime HTTP /api/models/load calls.
            allow_unsafe_pickle=False,
            initial_models=initial_models or None,
            initial_model_specs=initial_model_specs or None,
            frags_root=args.frags_root,
            initial_frag_stores=initial_frag_stores or None,
            moodspy_dir=args.moodspy_dir,
            allow_runtime_motifs_load=allow_runtime_motifs_load,
            motifs_root=motifs_root,
            initial_motif_collections=initial_motif_collections or None,
            allow_runtime_db_switch=allow_runtime_db_switch,
            db_root=db_root,
            auth_token=auth_token,
            heavy_query_timeout=args.heavy_query_timeout,
        )
    except ModelStartupError as exc:
        if args.debug:
            raise
        _exit_model_error(str(exc))
    # A wildcard bind address is not a usable Host header; open the loopback URL instead.
    open_host = "127.0.0.1" if is_wildcard else bare_host
    if ":" in open_host:  # IPv6 literal
        open_host = f"[{open_host}]"
    url = f"http://{open_host}:{args.port}"
    if auth_token is not None:
        url += f"/?token={auth_token}"
    # Flush: with stdout redirected to a job log, the token URL must not sit in a buffer.
    print(f"Misha Genome Browser running at {url}", flush=True)

    if not args.no_open and not _has_display():
        print("No display detected; not opening a browser. Open the URL above yourself.", flush=True)
    elif not args.no_open:
        def _open() -> None:
            time.sleep(0.8)
            webbrowser.open(url)
        threading.Thread(target=_open, daemon=True).start()

    uvicorn.run(app, host=bare_host, port=args.port, log_level="info")


if __name__ == "__main__":
    main()
