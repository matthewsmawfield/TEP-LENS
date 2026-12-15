import numpy as np
import pytest

from scripts.steps.step_05_tdcosmo_shear import (
    exceeds_delay_measurement_noise,
    load_provenance,
    parse_pair,
    pair_shift,
)
from scripts.utils.tep_config import KAPPA_LENS
from scripts.steps.step_11_model_dependence import wilcoxon_permutation_test
from scripts.steps.step_41_null_channel_discriminator import build_contrast
from scripts.steps.step_42_precision_persistence import fit_precision_limit
from scripts.steps.step_36c_sn2025wny_action_delay import (
    ARCSEC_RAD,
    C_SI,
    G_SI,
    M_SUN,
    MPC_M,
    POS,
    THETA_E1,
    THETA_E2,
    Z_L,
    Z_S,
    _dc,
    los_u,
    sis_sigma_ms,
    sis_virial_radius_m,
)


def test_predicted_shift_is_compared_to_delay_error():
    pair = {
        "tep_predicted_shift_days": -0.4,
        "dt_err_days": 3.0,
        "tep_shift_err_days": 0.03,
    }
    assert not exceeds_delay_measurement_noise(pair)
    assert exceeds_delay_measurement_noise(dict(pair, dt_err_days=0.2))


def test_family_sign_flip_preserves_mixed_signs_within_family():
    result = wilcoxon_permutation_test(np.array([1.0, -4.0, 2.0]), ["A", "A", "B"])
    assert result["p_value_one_sided"] == 0.75


def test_covariance_corrected_contrast_retains_a_sign_mismatch():
    contrast = build_contrast("system", {
        "unit_sensitivity_days_per_kappa": 10.0,
        "residual_days": 3.0,
        "residual_sigma_days": 4.0,
        "observed_delay_days": -20.0,
    })
    assert contrast["r_aligned"] == -3.0
    assert contrast["sigma"] == 4.0
    assert contrast["baseline"] == 20.0
    assert not contrast["sign_match"]


def test_shared_delay_noise_only_adds_intercept_variance():
    model_sigma = np.array([1.0, 2.0, 4.0, 8.0])
    residuals = np.array([3.0, 4.0, 5.5, 9.0])
    estimate, sigma, chi2, dof = fit_precision_limit(model_sigma, residuals, 0.0)
    shared_estimate, shared_sigma, shared_chi2, shared_dof = fit_precision_limit(
        model_sigma, residuals, 5.0
    )
    np.testing.assert_allclose(shared_estimate, estimate)
    assert shared_sigma[0] ** 2 == pytest.approx(sigma[0] ** 2 + 25.0)
    assert shared_sigma[1] == pytest.approx(sigma[1])
    assert shared_chi2 == pytest.approx(chi2)
    assert shared_dof == dof == 2


# ------------------------------------------------------------------
# Provenance-table regression tests (issues.md #67)
# ------------------------------------------------------------------

def test_provenance_denominator_quasar_15_sn_1():
    """Quasar tally denominator is 15; SN Encore is a separate row."""
    systems = load_provenance()
    quasar_rows = sum(
        len(s["delays"])
        for s in systems.values()
        if s["type"] == "quasar" and not s.get("proxy_exclusion")
    )
    sn_rows = sum(
        len(s["delays"]) for s in systems.values()
        if s["type"] == "supernova"
    )
    assert quasar_rows == 15
    assert sn_rows == 1
    assert systems["SN Encore"]["type"] == "supernova"
    assert systems["PG1115+080"]["proxy_exclusion"]


def test_pair_orientation_parsing():
    assert parse_pair("D-B") == ("D", "B")
    assert parse_pair("1b-1a") == ("1b", "1a")
    assert parse_pair("A-D") == ("A", "D")


def test_des0408_provenance_contamination_rejected():
    """The cross-system -128.4 (DES0407-5006 AB) row must never reappear;
    DES0408 rows are AB/AD/BD = -112.1/-155.5/-42.4 (Courbin et al. 2018)."""
    systems = load_provenance()
    des = systems["DES0408-5354"]
    vals = {r["pair"]: r["value_days"] for r in des["delays"]}
    assert vals == {"A-B": -112.1, "A-D": -155.5, "B-D": -42.4}
    assert all(abs(v - (-128.4)) > 1e-9 for v in vals.values())
    assert "C-B" not in vals and "C-A" not in vals


def test_rxj1131_b1608_b_referenced_survivors():
    """The two noise-ceiling survivors are the B-referenced D-B pairs."""
    systems = load_provenance()
    rxj = systems["RXJ1131-1231"]
    assert rxj["reference_image"] == "B"
    assert {r["pair"] for r in rxj["delays"]} == {"A-B", "C-B", "D-B"}
    b16 = systems["B1608+656"]
    assert b16["reference_image"] == "B"
    assert {r["pair"] for r in b16["delays"]} == {"A-B", "C-B", "D-B"}
    # Known-answer central values from the adjudication
    shift_rxj, _, _ = pair_shift(rxj["flux_ratios"], "D-B", 91.4)
    assert abs(shift_rxj) == pytest.approx(4.707, abs=0.001)
    assert abs(shift_rxj) > 1.5
    shift_b16, _, _ = pair_shift(b16["flux_ratios"], "D-B", 77.0)
    assert abs(shift_b16) == pytest.approx(2.096, abs=0.001)
    assert abs(shift_b16) > 1.5


def test_signed_delay_pair_reversal_invariance():
    """Reversing a pair reverses both dt and the log flux ratio, so their
    product — the signed shift — is exactly invariant. This is the
    internal-consistency property the signed-delay convention provides."""
    fluxes = {"D": 0.11, "B": 0.95}
    s_fwd, _, _ = pair_shift(fluxes, "D-B", 91.4)
    s_rev, _, _ = pair_shift(fluxes, "B-D", -91.4)
    assert s_rev == pytest.approx(s_fwd, rel=1e-12)
    assert s_fwd > 0


def test_tally_uses_measurement_error_not_proxy_error():
    """The pass criterion compares |shift| to dt_err_days; the tiny
    proxy-propagated error must not drive a pass."""
    pair = {
        "tep_predicted_shift_days": -0.4,
        "dt_err_days": 3.0,
        "proxy_propagated_err_days": 0.03,
    }
    assert not exceeds_delay_measurement_noise(pair)
    assert exceeds_delay_measurement_noise(dict(pair, dt_err_days=0.2))



def _sn2025wny_geometry():
    dl = _dc(Z_L) / (1.0 + Z_L)
    ds = _dc(Z_S) / (1.0 + Z_S)
    dls = (_dc(Z_S) - _dc(Z_L)) / (1.0 + Z_S)
    sigma1 = sis_sigma_ms(THETA_E1 * ARCSEC_RAD, ds, dls)
    sigma2 = sis_sigma_ms(THETA_E2 * ARCSEC_RAD, ds, dls)
    b_vec = {}
    for im in ("A", "D"):
        p = np.asarray(POS[im]) * ARCSEC_RAD * dl
        b_vec[im] = {
            "G1": p - np.asarray(POS["G1"]) * ARCSEC_RAD * dl,
            "G2": p - np.asarray(POS["G2"]) * ARCSEC_RAD * dl,
        }
    return dl, sigma1, sigma2, b_vec


def _dt_days(im, fb, hmax_m, sigma1, sigma2, b_vec, rv1, rv2):
    z, u, *_ = los_u(
        b_vec[im]["G1"], b_vec[im]["G2"], sigma1, sigma2, fb, hmax_m,
        rvir1_m=rv1, rvir2_m=rv2,
    )
    return (1.0 + Z_L) * float(np.trapezoid(u, z)) / C_SI / 86400.0


def test_sn2025wny_truncated_halo_is_virial_and_converged():
    _, sigma1, sigma2, b_vec = _sn2025wny_geometry()
    rv1 = sis_virial_radius_m(sigma1, Z_L)
    rv2 = sis_virial_radius_m(sigma2, Z_L)

    # The overdensity solve gives galaxy/group-scale halos, with the same
    # sigma scaling as the underlying finite isothermal mass normalization.
    assert rv1 / MPC_M == pytest.approx(0.473, abs=0.002)
    assert rv2 / MPC_M == pytest.approx(0.324, abs=0.002)
    assert rv1 / rv2 == pytest.approx(sigma1 / sigma2, rel=1e-12)
    mvir1 = 2.0 * sigma1 ** 2 * rv1 / G_SI / M_SUN
    assert mvir1 == pytest.approx(1.70e13, rel=0.01)

    def dt_ad(hmax_m, scale=1.0):
        return (
            _dt_days("A", 0.35, hmax_m, sigma1, sigma2, b_vec, scale * rv1, scale * rv2)
            - _dt_days("D", 0.35, hmax_m, sigma1, sigma2, b_vec, scale * rv1, scale * rv2)
        )

    dt2 = dt_ad(2.0 * MPC_M)
    dt4 = dt_ad(4.0 * MPC_M)
    assert dt2 == pytest.approx(9.85, abs=0.02)
    assert 0.0 < dt4 - dt2 < 0.25
    assert abs(dt_ad(2.0 * MPC_M, 0.75) - dt2) < 0.1
    assert abs(dt_ad(2.0 * MPC_M, 1.25) - dt2) < 0.1
