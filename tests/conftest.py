"""Shared pytest fixtures for global pymisha state isolation."""

from __future__ import annotations

from pathlib import Path

import pytest


@pytest.fixture(autouse=True)
def _isolate_pymisha_state():
    """Save and restore global pymisha root, multitasking flag, and vtrack cache."""
    try:
        import pymisha as pm
    except ImportError:
        yield
        return

    had_multitasking = "multitasking" in pm.CONFIG
    prev_multitasking = pm.CONFIG.get("multitasking")
    prev_root: str | None = None
    try:
        raw_root = pm.groot()
        if raw_root and Path(str(raw_root)).exists():
            prev_root = str(raw_root)
    except Exception:
        prev_root = None

    try:
        yield
    finally:
        cache_clear = getattr(pm, "gvtrack_cache_clear", None)
        if callable(cache_clear):
            try:
                cache_clear()
            except Exception:
                pass

        if had_multitasking:
            pm.CONFIG["multitasking"] = prev_multitasking
        elif "multitasking" in pm.CONFIG:
            try:
                del pm.CONFIG["multitasking"]
            except Exception:
                pass

        if prev_root is not None and Path(prev_root).exists():
            try:
                cur_root = None
                try:
                    cur_root = pm.groot()
                except Exception:
                    cur_root = None
                if cur_root != prev_root:
                    pm.gsetroot(prev_root)
                if callable(cache_clear):
                    cache_clear()
            except Exception:
                pass
