"""Pure helpers: chromosome-name ordering and reading track headers straight from disk."""

from __future__ import annotations

import os
import re
from typing import Any, Callable

import yaml


_ROMAN_CHROM_RE = re.compile(r"^(?=[IVX])X{0,3}(?:IX|IV|V?I{0,3})$")
_ROMAN_DIGITS = {"I": 1, "V": 5, "X": 10}
_MITO_CHROM_NAMES = ("m", "mt", "mito", "mtdna")


def _chrom_suffix(chrom: str) -> str:
    return chrom[3:] if chrom[:3].lower() == "chr" else chrom


def _is_alt_chrom(chrom: str) -> bool:
    """Alt / random / unplaced contigs: ``chrUn...``, or a ``_random`` / ``_alt`` / ``_fix`` style name."""
    lower = chrom.lower()
    return "_" in lower or "random" in lower or re.match(r"^(?:chrun|un(?![a-z]))", lower) is not None


def _roman_value(numeral: str) -> int:
    values = [_ROMAN_DIGITS[c] for c in numeral]
    return sum(-v if v < nxt else v for v, nxt in zip(values, values[1:] + [0]))


def _make_chrom_sort_key(names: list[str]) -> Callable[[str], tuple[int, int, str, str]]:
    """Sort key for one genome's chromosome names: main (numbered, arms, X, Y, M), other, alt.

    Whether ``I``/``V``/``X`` are Roman numerals depends on the whole set: ``chrX`` is
    chromosome 10 in yeast (which has ``chrIX``/``chrXI``) but a sex chromosome in
    C. elegans (``chrI``..``chrV``) and in human / mouse.
    """
    suffixes = {_chrom_suffix(n) for n in names if not _is_alt_chrom(n)}
    roman = (
        not any(re.match(r"^\d+[LR]?$", s) for s in suffixes)
        and sum(1 for s in suffixes if "I" in s and _ROMAN_CHROM_RE.match(s)) >= 2
    )
    x_is_ten = "IX" in suffixes or "XI" in suffixes

    def key(chrom: str) -> tuple[int, int, str, str]:
        if _is_alt_chrom(chrom):
            return (3, 0, "", chrom)
        suffix = _chrom_suffix(chrom)
        m = re.match(r"^(\d+)([LR]?)$", suffix)
        if m:
            return (0, int(m.group(1)), m.group(2), chrom)
        if roman and _ROMAN_CHROM_RE.match(suffix) and (suffix != "X" or x_is_ten):
            return (0, _roman_value(suffix), "", chrom)
        lower = suffix.lower()
        if lower == "x":
            return (0, 1000, "", chrom)
        if lower == "y":
            return (0, 1001, "", chrom)
        if lower in _MITO_CHROM_NAMES:
            return (0, 1002, "", chrom)
        return (2, 0, "", chrom)

    return key


_TRACK_HEADER_SIGNATURES: dict[int, tuple[str, int]] = {
    -1: ("sparse", 1),
    -8: ("array", 1),
    -9: ("rectangles", 2),
    -10: ("points", 2),
}
_MAX_DENSE_BIN_SIZE = 100_000_000
_NON_TRACK_EXTS = (".txt", ".md", ".yaml", ".yml", ".json", ".tsv", ".csv", ".log")
_NON_TRACK_NAMES = ("readme", "license", "notes")


def _is_non_track_filename(name: str) -> bool:
    lower = name.lower()
    return lower in _NON_TRACK_NAMES or lower.endswith(_NON_TRACK_EXTS)


def _sniff_track_dir(path: str) -> tuple[str, int, int | None] | None:
    """(type, dimensions, bin_size) from a track directory's header bytes; None if unrecognised.

    Indexed tracks keep the type in ``track.idx``; per-chromosome tracks start every data
    file with an int32 signature (positive = dense bin size).
    """

    def read(name: str, size: int) -> bytes:
        with open(os.path.join(path, name), "rb") as fh:
            return fh.read(size)

    def from_signature(data: bytes, *, max_dense_bin_size: int | None = None) -> tuple[str, int, int | None] | None:
        if len(data) < 4:
            return None
        sig = int.from_bytes(data[:4], "little", signed=True)
        if sig > 0:
            if max_dense_bin_size is not None and sig > max_dense_bin_size:
                return None
            return ("dense", 1, sig)
        known = _TRACK_HEADER_SIGNATURES.get(sig)
        return (*known, None) if known else None

    try:
        idx = read("track.idx", 16)
    except FileNotFoundError:
        with os.scandir(path) as entries:
            for entry in entries:
                if entry.name.startswith(".") or _is_non_track_filename(entry.name) or not entry.is_file():
                    continue
                try:
                    data = read(entry.name, 4)
                except OSError:
                    continue
                if len(data) == 4:
                    found = from_signature(data, max_dense_bin_size=_MAX_DENSE_BIN_SIZE)
                    if found is not None:
                        return found
        return None
    if len(idx) < 16:
        return None
    kind = int.from_bytes(idx[12:16], "little")
    if idx[:8] == b"MISHT2D\x00":
        return ("points" if kind == 1 else "rectangles", 2, None)
    if idx[:8] != b"MISHATDX":
        return None
    if kind == 1:
        return ("sparse", 1, None)
    if kind == 2:
        return ("array", 1, None)
    if kind == 0:
        found = from_signature(read("track.dat", 4))
        return found if found and found[0] == "dense" else None
    return None


def _read_track_attributes_file(path: str) -> dict[str, str]:
    """Track attributes straight from the track directory (same files pymisha reads)."""
    try:
        with open(os.path.join(path, ".attributes"), "rb") as fh:
            raw = fh.read()
        if not raw:
            return {}
        if raw.endswith(b"\x00"):
            raw = raw[:-1]
        parts = [p.decode("utf-8", errors="replace") for p in raw.split(b"\x00")]
        return {k: v for k, v in zip(parts[::2], parts[1::2]) if k}
    except FileNotFoundError:
        pass
    try:
        with open(os.path.join(path, ".attributes.yaml"), encoding="utf-8") as fh:
            raw = yaml.safe_load(fh) or {}
    except FileNotFoundError:
        return {}
    return {str(k): str(v) for k, v in raw.items() if v is not None}


def _read_track_header_info(item: tuple[str, str]) -> dict[str, Any] | None:
    """Catalog entry for (name, directory) using file I/O only, so it is safe in a thread."""
    track, path = item
    try:
        found = _sniff_track_dir(path)
        if found is None:
            return None
        attrs = _read_track_attributes_file(path)
    except Exception:
        return None
    return {
        "name": track,
        "type": found[0],
        "dimensions": found[1],
        "bin_size": found[2],
        "description": attrs.get("description", ""),
        "attributes": attrs,
    }
