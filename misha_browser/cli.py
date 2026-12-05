"""CLI entry point for launching misha-browser."""

from __future__ import annotations

import argparse
import sys
import threading
import time
import webbrowser
from pathlib import Path

import uvicorn

from .server import create_app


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

    print(f"Connecting to Misha DB: {db_path}")
    app = create_app(db_path=db_path, datasets=args.dataset)
    url = f"http://{args.host}:{args.port}"
    print(f"Misha Genome Browser running at {url}")

    if not args.no_open:
        def _open() -> None:
            time.sleep(0.8)
            webbrowser.open(url)
        threading.Thread(target=_open, daemon=True).start()

    uvicorn.run(app, host=args.host, port=args.port, log_level="info")


if __name__ == "__main__":
    main()
