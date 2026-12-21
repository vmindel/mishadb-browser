"""Unit tests for WEXAC VOVA_MODULES default search paths and resolution."""

from __future__ import annotations

import os
import sys
from pathlib import Path

import pytest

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


def test_resolve_cuthead_pkg_dir_precedence_and_fallback(tmp_path: Path, monkeypatch):
    explicit_dir = tmp_path / "cuthead_explicit"
    env_dir = tmp_path / "cuthead_env"
    default_dir = tmp_path / "cuthead_default"
    missing_dir = tmp_path / "does_not_exist"
    for d in (explicit_dir, env_dir, default_dir):
        d.mkdir()

    monkeypatch.setenv("CUTHEAD_PKG_DIR", str(env_dir))
    monkeypatch.setattr(models, "_DEFAULT_CUTHEAD_PKG_DIRS", (str(missing_dir), str(default_dir)))

    assert models.resolve_cuthead_pkg_dir(str(explicit_dir)) == os.path.abspath(str(explicit_dir))
    assert models.resolve_cuthead_pkg_dir(None) == os.path.abspath(str(env_dir))

    monkeypatch.setenv("CUTHEAD_PKG_DIR", str(missing_dir))
    assert models.resolve_cuthead_pkg_dir(str(missing_dir)) == os.path.abspath(str(default_dir))

    monkeypatch.delenv("CUTHEAD_PKG_DIR", raising=False)
    assert models.resolve_cuthead_pkg_dir() == os.path.abspath(str(default_dir))

    monkeypatch.setattr(models, "_DEFAULT_CUTHEAD_PKG_DIRS", (str(missing_dir),))
    assert models.resolve_cuthead_pkg_dir() is None


def test_import_pymisha_nn_behavioral_resolution_and_error(tmp_path: Path, monkeypatch):
    import builtins

    fake_root = _make_pymisha_nn_checkout(tmp_path / "pmnn_checkout")
    (fake_root / "pymisha_nn" / "__init__.py").write_text("SENTINEL = 'from_fake_pmnn'\n", encoding="utf-8")
    empty_dir = tmp_path / "empty_pmnn"
    empty_dir.mkdir()

    saved_sys_path = list(sys.path)
    monkeypatch.setattr(sys, "path", saved_sys_path)
    monkeypatch.delitem(sys.modules, "pymisha_nn", raising=False)
    monkeypatch.setenv("PYMISHA_NN_DIR", str(fake_root))
    monkeypatch.setattr(models, "_DEFAULT_PYMISHA_NN_DIRS", (str(empty_dir),))
    orig_import = builtins.__import__
    fake_abs = os.path.abspath(str(fake_root))

    def _block_pmnn(name, *args, **kwargs):
        if name == "pymisha_nn" and fake_abs not in sys.path:
            raise ImportError("no pymisha_nn")
        return orig_import(name, *args, **kwargs)

    monkeypatch.setattr(builtins, "__import__", _block_pmnn)

    mod = models.import_pymisha_nn()
    assert mod.SENTINEL == "from_fake_pmnn"
    assert fake_abs in sys.path

    # Verify fallback error when pymisha_nn cannot be imported anywhere.
    monkeypatch.delitem(sys.modules, "pymisha_nn", raising=False)
    monkeypatch.delenv("PYMISHA_NN_DIR", raising=False)
    monkeypatch.setattr(models, "_DEFAULT_PYMISHA_NN_DIRS", (str(empty_dir),))
    monkeypatch.setattr(sys, "path", [p for p in sys.path if p != fake_abs])
    with pytest.raises(ImportError, match="PYMISHA_NN_DIR|pymisha-nn-dir"):
        models.import_pymisha_nn()


def test_import_pyvplot_env_precedence_and_error(tmp_path: Path, monkeypatch):
    import builtins

    # Support both <PYVPLOT_DIR>/src/pyvplot and <PYVPLOT_DIR>/pyvplot layouts.
    src_layout = tmp_path / "pv_src_repo"
    (src_layout / "src" / "pyvplot").mkdir(parents=True)
    (src_layout / "src" / "pyvplot" / "__init__.py").write_text("SOURCE = 'src_layout'\n", encoding="utf-8")

    direct_layout = tmp_path / "pv_direct_repo"
    (direct_layout / "pyvplot").mkdir(parents=True)
    (direct_layout / "pyvplot" / "__init__.py").write_text("SOURCE = 'direct_layout'\n", encoding="utf-8")

    empty_dir = tmp_path / "pv_empty"
    empty_dir.mkdir()

    monkeypatch.setattr(sys, "path", list(sys.path))
    monkeypatch.setattr(fragments, "_DEFAULT_PYVPLOT_SRC_DIRS", (str(empty_dir),))
    monkeypatch.setattr(Path, "home", classmethod(lambda cls: tmp_path / "fake_home"))
    orig_import = builtins.__import__
    src_abs = str((src_layout / "src").resolve())
    direct_abs = str(direct_layout.resolve())

    def _block_pv(name, *args, **kwargs):
        if name == "pyvplot" and src_abs not in sys.path and direct_abs not in sys.path:
            raise ImportError("no pyvplot")
        return orig_import(name, *args, **kwargs)

    monkeypatch.setattr(builtins, "__import__", _block_pv)

    # src/pyvplot layout via PYVPLOT_DIR
    monkeypatch.delitem(sys.modules, "pyvplot", raising=False)
    monkeypatch.setenv("PYVPLOT_DIR", str(src_layout))
    pv_mod = fragments.import_pyvplot()
    assert pv_mod.SOURCE == "src_layout"

    # Direct pyvplot/ layout via PYVPLOT_DIR
    monkeypatch.setattr(sys, "path", [p for p in sys.path if str(src_layout) not in p])
    monkeypatch.delitem(sys.modules, "pyvplot", raising=False)
    monkeypatch.setenv("PYVPLOT_DIR", str(direct_layout))
    pv_mod2 = fragments.import_pyvplot()
    assert pv_mod2.SOURCE == "direct_layout"

    # Helpful error when missing everywhere
    monkeypatch.setattr(sys, "path", [p for p in sys.path if str(direct_layout) not in p])
    monkeypatch.delitem(sys.modules, "pyvplot", raising=False)
    monkeypatch.delenv("PYVPLOT_DIR", raising=False)
    with pytest.raises(ImportError, match="PYVPLOT_DIR"):
        fragments.import_pyvplot()
