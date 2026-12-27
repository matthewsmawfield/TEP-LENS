"""Independent small-grid checks for the Step 13 covariance integration."""
import importlib.util
from pathlib import Path

import numpy as np
from scipy.special import logsumexp
from scipy.stats import halfnorm, multivariate_normal, norm

ROOT = Path(__file__).resolve().parents[1]
SPEC = importlib.util.spec_from_file_location(
    "lens_step13", ROOT / "scripts/steps/step_13_bayes_model_comparison.py"
)
STEP = importlib.util.module_from_spec(SPEC)
SPEC.loader.exec_module(STEP)


def test_evidence_matches_direct_gaussian_grid():
    delta = np.array([2.0, -1.0, 4.0])
    sig = np.array([1.0, 2.0, 1.5])
    tau = np.array([0.0, 1.0, 2.0])
    alpha = np.array([-0.2, 0.0, 0.2])
    result = STEP.evaluate_scenario_exact_cov(
        delta, sig, 0.7, 1.2, 3.0, tau, alpha, 2.0, 0.2, sigma_mu=0.5
    )
    def log_likelihood(offset, t):
        cov = np.diag(sig**2 + t**2) + (0.7**2 + 0.5**2) * np.ones((3, 3))
        return multivariate_normal.logpdf(delta, mean=np.full(3, offset), cov=cov)

    tau_prior = halfnorm.logpdf(tau, scale=2.0)
    expected_gr = logsumexp([log_likelihood(0.0, t) for t in tau] + tau_prior)
    expected_fixed = logsumexp([log_likelihood(1.2, t) for t in tau] + tau_prior)
    terms = [
        log_likelihood(a * 3.0, t) + halfnorm.logpdf(t, scale=2.0)
        + norm.logpdf(a, scale=0.2)
        for t in tau for a in alpha
    ]
    expected_free = logsumexp(terms) + np.log(0.2)
    np.testing.assert_allclose(result["logZ_gr"], expected_gr)
    np.testing.assert_allclose(result["logZ_tep_fixed"], expected_fixed)
    np.testing.assert_allclose(result["logZ_tep_free"], expected_free)
