import numpy as np
import pytest

from scripts.steps.step_05_tdcosmo_shear import exceeds_delay_measurement_noise
from scripts.steps.step_11_model_dependence import wilcoxon_permutation_test
from scripts.steps.step_41_null_channel_discriminator import build_contrast
from scripts.steps.step_42_precision_persistence import fit_precision_limit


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
