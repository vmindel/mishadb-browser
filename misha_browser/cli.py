"""CLI entry point for launching misha-browser."""

from __future__ import annotations

import argparse
import sys
import threading
import time
import webbrowser
from pathlib import Path

import uvicorn

from .server import DEFAULT_ALLOWED_HOSTS, create_app

LOOPBACK_HOSTS = {"127.0.0.1", "localhost", "::1"}


def parse_args(argv: list[str] | None = None) -> argparse.Namespace:
    parser = argparse.ArgumentParser(
        prog="misha-browser",
        description="Launch an IGV-style genome browser connected to a pymisha DB.",
    )
    parser.add_argument(
        "--db",
        default="db",
        help="Path to the misha database root directory (default: ./db)",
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
    return parser.parse_args(argv)


def main(argv: list[str] | None = None) -> None:
    args = parse_args(argv)
    db_path = Path(args.db).expanduser().resolve()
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

    print(f"Connecting to Misha DB: {db_path}")
    app = create_app(db_path=db_path, datasets=args.dataset, allowed_hosts=allowed_hosts)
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
