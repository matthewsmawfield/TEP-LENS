"""Regression tests for Issue #120: COSMOGRAIL collision-free ingestion, filter gate, and Step 31 calibration."""

import json
import sys
from pathlib import Path

import numpy as np

LENS_ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(LENS_ROOT / "scripts" / "steps"))

import step_30_cosmograil_temporal_shear as s30  # noqa: E402


def test_sparse_curve_never_bypasses_bandpass_filter():
    # 17-epoch curve (like q2237_vakulik) MUST return all-NaN, never the unfiltered input
    t = np.linspace(0.0, 1800.0, 17)
    mag = 17.0 + 0.1 * np.sin(2.0 * np.pi * t / 300.0)
    err = np.full(17, 0.02)
    lc = s30.LightCurve("A", t, mag, err)
    bp = s30.bandpass_filter(lc, tau_center=40.0, fill_nan_with_zero=False)
    assert np.all(np.isnan(bp.mag)), "bandpass_filter silently bypassed filtering on sparse curve!"


def test_q2237_vakulik_rejected_and_jaa_dense_preserved_without_collision():
    data_dir = LENS_ROOT / "data" / "cosmograil"
    vakulik = s30.parse_multiband_csv(data_dir / "q2237_vakulik_JAA420_447_V.csv")
    assert vakulik is None, "17-epoch vakulik curve should be rejected by uniform >=40-epoch gate"

    jaa_v = s30.parse_multiband_csv(data_dir / "q2237_JAA637A89_V.csv")
    assert jaa_v is not None
    assert "JAA637A89" in jaa_v.system_id
    assert len(jaa_v.light_curves["A"].t) >= 150


def test_step_30_and_step_31_archived_outputs_invariants():
    s30_out = json.loads((LENS_ROOT / "results" / "outputs" / "step_30_cosmograil_temporal_shear.json").read_text())
    summ = s30_out["summary"]
    # Zero silent overwrite mismatch
    assert summ["n_pairs_analyzed"] == summ["n_pairs_in_systems_dict"] == 64
    assert summ["rdb_primary_subset"]["n_machine_zero"] == 0
    assert summ["n_significant_2sigma"] == 0
    # Dense JAA Q2237 curves preserved, sparse vakulik explicitly listed as excluded
    assert "Q2237_JAA637A89_V" in s30_out["systems"]
    assert "Q2237_JAA637A89_I" in s30_out["systems"]
    excluded_names = {e["file"] for e in s30_out["excluded_sparse_files"]}
    assert "q2237_vakulik_JAA420_447_V.csv" in excluded_names

    s31_out = json.loads((LENS_ROOT / "results" / "outputs" / "step_31_cosmograil_validation.json").read_text())
    prod = s31_out["production_shear_injection_recovery"]
    assert prod["recovery_slope"] > 0.4
    assert prod["single_pair_2sigma_detection_floor_days_per_decade"] < 40.0
    ml = s31_out["microlensing_injection"]
    assert ml["status"] == "SENSITIVE_TO_MICROLENSING"
    assert ml["calibrated_pass_threshold"]["max_abs_gamma_days_per_decade"] <= 10.0
