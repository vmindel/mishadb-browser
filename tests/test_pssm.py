"""Unit tests for motif parsing and calibration (no Misha DB required)."""

from __future__ import annotations

import numpy as np
import pandas as pd
import pytest

from misha_browser.pssm import (
    calibrate_pssm,
    iupac_to_pssm,
    normalize_pssm_df,
    parse_matrix_text,
    parse_motif_file_text,
    pssm_consensus,
)
from misha_browser.worker import nan_to_zero_expr, vtrack_kwargs


def test_iupac_roundtrip_consensus():
    df = iupac_to_pssm("CACGTG")
    assert list(df.columns) == ["A", "C", "G", "T"]
    assert pssm_consensus(df) == "CACGTG"


def test_iupac_rejects_bad_input():
    with pytest.raises(ValueError):
        iupac_to_pssm("AC")
    with pytest.raises(ValueError):
        iupac_to_pssm("ACGXT")


def test_matrix_text_with_header_and_counts():
    text = "A C G T\n10 0 0 0\n0 10 0 0\n0 0 5 5\n"
    df = parse_matrix_text(text)
    assert df.shape == (3, 4)
    np.testing.assert_allclose(df.sum(axis=1), 1.0)
    assert df.iloc[2]["G"] == pytest.approx(0.5)


def test_matrix_text_with_position_column():
    df = parse_matrix_text("1 0.7 0.1 0.1 0.1\n2 0.1 0.7 0.1 0.1\n3 0.1 0.1 0.7 0.1\n")
    assert pssm_consensus(df) == "ACG"


def test_normalize_rejects_negative_and_short():
    with pytest.raises(ValueError):
        normalize_pssm_df(pd.DataFrame([[1, -1, 0, 0]] * 3, columns=list("ACGT")))
    with pytest.raises(ValueError):
        normalize_pssm_df(pd.DataFrame([[1, 0, 0, 0]] * 2, columns=list("ACGT")))


def test_auto_detects_plain_matrix():
    parsed = parse_motif_file_text("0.9 0.03 0.03 0.04\n0.03 0.9 0.03 0.04\n0.03 0.03 0.9 0.04\n")
    assert list(parsed) == ["custom_motif"]


def test_calibration_orders_min_max():
    lo, hi = calibrate_pssm(iupac_to_pssm("TGACTCA"))
    assert lo < hi


def test_nan_to_zero_expr_evaluates_once():
    expr = nan_to_zero_expr("a + b")
    assert expr.count("a + b") == 1


def test_vtrack_kwargs():
    assert vtrack_kwargs({"func": "kmer.frac", "kmer": "CG", "strand": 1, "sshift": -5, "eshift": 5}) == {
        "func": "kmer.frac",
        "kmer": "CG",
        "strand": 1,
        "sshift": -5,
        "eshift": 5,
    }
    assert vtrack_kwargs({"func": "avg", "params": None, "sshift": 0, "eshift": 0}) == {"func": "avg"}
