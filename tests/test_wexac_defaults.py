"""Unit tests for WEXAC VOVA_MODULES default search paths and resolution."""

from __future__ import annotations

import os
from pathlib import Path

from misha_browser import fragments, models


def _make_pymisha_nn_checkout(root: Path) -> Path:
    (root / "pymisha_nn").mkdir(parents=True)
    return root


def test_default_pymisha_nn_dirs_prefer_vova_modules():
    dirs = models._DEFAULT_PYMISHA_NN_DIRS
    linux_vova = "/home/labs/barkailab/vovam/VOVA_MODULES/pymisha_nn"
    mac_vova = "/Volumes/barkailab/vovam/VOVA_MODULES/pymisha_nn"
    linux_legacy = "/home/labs/barkailab/vovam/projects/pymisha_nn"
    mac_legacy = "/Volumes/barkailab/vovam/projects/pymisha_nn"

    assert linux_vova in dirs
    assert mac_vova in dirs
    assert linux_legacy in dirs
    assert mac_legacy in dirs
    assert dirs.index(linux_vova) < dirs.index(linux_legacy)
    assert dirs.index(mac_vova) < dirs.index(linux_legacy)
    assert dirs.index(linux_vova) < dirs.index(mac_legacy)
    assert dirs.index(mac_vova) < dirs.index(mac_legacy)


def test_default_pyvplot_src_dirs_prefer_vova_modules():
    dirs = fragments._DEFAULT_PYVPLOT_SRC_DIRS
    linux_vova = "/home/labs/barkailab/vovam/VOVA_MODULES/pyvplot/src"
    mac_vova = "/Volumes/barkailab/vovam/VOVA_MODULES/pyvplot/src"
    linux_legacy = "/home/labs/barkailab/vovam/projects/pyvplot/src"
    mac_legacy = "/Volumes/barkailab/vovam/projects/pyvplot/src"

    assert linux_vova in dirs
    assert mac_vova in dirs
    assert linux_legacy in dirs
    assert mac_legacy in dirs
    assert dirs.index(linux_vova) < dirs.index(linux_legacy)
    assert dirs.index(mac_vova) < dirs.index(linux_legacy)
    assert dirs.index(linux_vova) < dirs.index(mac_legacy)
    assert dirs.index(mac_vova) < dirs.index(mac_legacy)


def test_default_cuthead_pkg_dirs_include_linux_and_macos():
    dirs = models._DEFAULT_CUTHEAD_PKG_DIRS
    linux_dir = "/home/labs/barkailab/vovam/KLF_paper_analysis/cherimoya_trial/vplot2d"
    mac_dir = "/Volumes/barkailab/vovam/KLF_paper_analysis/cherimoya_trial/vplot2d"

    assert linux_dir in dirs
    assert mac_dir in dirs
    assert len(set(dirs)) == len(dirs)


def test_resolve_pymisha_nn_dir_precedence_and_fallback(tmp_path: Path, monkeypatch):
    explicit_dir = _make_pymisha_nn_checkout(tmp_path / "explicit")
    env_dir = _make_pymisha_nn_checkout(tmp_path / "env")
    default_dir = _make_pymisha_nn_checkout(tmp_path / "default")
    invalid_dir = tmp_path / "invalid"
    invalid_dir.mkdir()

    monkeypatch.setenv("PYMISHA_NN_DIR", str(env_dir))
    monkeypatch.setattr(models, "_DEFAULT_PYMISHA_NN_DIRS", (str(invalid_dir), str(default_dir)))

    # Explicit path wins over env var and defaults.
    assert models.resolve_pymisha_nn_dir(str(explicit_dir)) == os.path.abspath(str(explicit_dir))

    # Env var wins over defaults when explicit is omitted.
    assert models.resolve_pymisha_nn_dir(None) == os.path.abspath(str(env_dir))

    # Invalid explicit/env candidates are skipped in favor of the first valid default.
    monkeypatch.setenv("PYMISHA_NN_DIR", str(invalid_dir))
    assert models.resolve_pymisha_nn_dir(str(invalid_dir)) == os.path.abspath(str(default_dir))

    # Unset env var still skips invalid defaults and resolves the synthetic checkout.
    monkeypatch.delenv("PYMISHA_NN_DIR", raising=False)
    assert models.resolve_pymisha_nn_dir() == os.path.abspath(str(default_dir))

    # Returns None when no candidate contains a pymisha_nn package directory.
    monkeypatch.setattr(models, "_DEFAULT_PYMISHA_NN_DIRS", (str(invalid_dir),))
    assert models.resolve_pymisha_nn_dir() is None
