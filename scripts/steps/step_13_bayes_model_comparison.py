#!/usr/bin/env python3
"""
TEP-LENS: Step 13 - Bayesian GR vs Proxy-Model Comparison

Implements an empirical-Bayesian model comparison using the per-model
residuals from step_07 with exact shared-observation covariance:

Data model:
  delta ~ MultivariateNormal(mu_shift * 1, C(tau))
  C(tau) = diag(sigma_mod^2 + tau^2) + (sigma_obs^2 + sigma_mu^2) * 1 1^T

Evaluated on BOTH ensembles:
  1. Primary delay-blind ensemble (N = 7, excluding post-blind Schuldt+2024,
     consistent with Appendix A.3's blindness criterion).
  2. Full 8-model ensemble (including supplementary post-blind Schuldt+2024).

Also computes the continuous Bayes-factor curve BF(sigma_mu) across
sigma_mu in [0, 40] days so sensitivity to the common-mode systematic bias
prior is fully transparent alongside the discrete ladder {0, 5, 10, 40} d.

Outputs:
  - results/outputs/step_13_bayes_model_comparison.json
  - results/figures/step_13_bayes_comparison.png
"""

import json
import sys
from pathlib import Path

import numpy as np
from scipy import stats
from scipy.special import logsumexp

PROJECT_ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(PROJECT_ROOT))
from scripts.utils.logger import print_status

STEP_NUM = "13"


def safe_json_default(obj):
    if hasattr(obj, "item"):
        return obj.item()
    raise TypeError(f"Object of type {type(obj)} is not JSON serializable")


def evaluate_scenario_exact_cov(
    deltas,
    sig_mod,
    sig_obs,
    r_tep,
    r_unit,
    tau_grid,
    kappa_grid,
    tau_prior_scale,
    alpha_prior_scale,
    sigma_mu=0.0,
):
    """Exact shared-observation covariance Bayesian evidence:
        C(tau) = diag(sig_mod^2 + tau^2) + (sig_obs^2 + sigma_mu^2) * 1 1^T
    """
    d_tau = float(tau_grid[1] - tau_grid[0])
    d_alpha = float(kappa_grid[1] - kappa_grid[0])
    tau_prior = stats.halfnorm.logpdf(tau_grid, loc=0.0, scale=tau_prior_scale)
    alpha_prior = stats.norm.logpdf(kappa_grid, loc=0.0, scale=alpha_prior_scale)
    neg_mask = kappa_grid <= 0.0
    alpha_neg_prior = stats.halfnorm.logpdf(-kappa_grid[neg_mask], loc=0.0, scale=alpha_prior_scale)

    # Weighted residual decomposition for diagonal plus shared covariance.
    # Splitting the contrast from the weighted mean avoids subtracting
    # nearly equal quadratic forms when the shared error is large.
    variances = sig_mod[None, :] ** 2 + tau_grid[:, None] ** 2
    weights = 1.0 / variances
    weight_sum = weights.sum(axis=1)
    mean = (weights @ deltas) / weight_sum
    scatter = np.sum(weights * (deltas - mean[:, None]) ** 2, axis=1)
    shared_var = sig_obs ** 2 + sigma_mu ** 2
    common_variance = 1.0 / weight_sum + shared_var
    logdet = np.log(variances).sum(axis=1) + np.log1p(shared_var * weight_sum)
    log_base = -0.5 * (len(deltas) * np.log(2.0 * np.pi) + logdet + scatter) + tau_prior

    def log_weights(offset):
        return log_base - 0.5 * (offset - mean) ** 2 / common_variance

    logZ_gr = float(logsumexp(log_weights(0.0)) + np.log(d_tau))
    logZ_tf = float(logsumexp(log_weights(r_tep)) + np.log(d_tau))

    joint = log_weights(kappa_grid[:, None] * r_unit)
    log_posterior = joint + alpha_prior[:, None]
    log_marg_alpha = logsumexp(log_posterior, axis=1)
    log_marg_tau = logsumexp(log_posterior, axis=0)
    logZ_tfree = float(logsumexp(log_marg_alpha) + np.log(d_tau * d_alpha))
    logZ_tfree_neg = float(
        logsumexp(joint[neg_mask] + alpha_neg_prior[:, None]) + np.log(d_tau * d_alpha)
    )

    p_tau = np.exp(log_marg_tau - logsumexp(log_marg_tau))
    p_alpha = np.exp(log_marg_alpha - logsumexp(log_marg_alpha))

    tau_mean = float(np.sum(tau_grid * p_tau))
    tau_p16 = float(np.interp(0.16, np.cumsum(p_tau), tau_grid))
    tau_p84 = float(np.interp(0.84, np.cumsum(p_tau), tau_grid))

    alpha_mean = float(np.sum(kappa_grid * p_alpha))
    alpha_p16 = float(np.interp(0.16, np.cumsum(p_alpha), kappa_grid))
    alpha_p84 = float(np.interp(0.84, np.cumsum(p_alpha), kappa_grid))

    log_bf_tf_gr = float(logZ_tf - logZ_gr)
    log_bf_tfree_gr = float(logZ_tfree - logZ_gr)
    log_bf_tfree_neg_gr = float(logZ_tfree_neg - logZ_gr)

    return {
        "sigma_mu_sys_days": float(sigma_mu),
        "logZ_gr": float(logZ_gr),
        "logZ_tep_fixed": float(logZ_tf),
        "logZ_tep_free": float(logZ_tfree),
        "logZ_tep_free_signed_negative": float(logZ_tfree_neg),
        "log_bf_tep_fixed_over_gr": float(log_bf_tf_gr),
        "log_bf_tep_free_over_gr": float(log_bf_tfree_gr),
        "log_bf_tep_free_signed_over_gr": float(log_bf_tfree_neg_gr),
        "bf_tep_fixed_over_gr": float(np.exp(min(log_bf_tf_gr, 700.0))),
        "bf_tep_free_over_gr": float(np.exp(min(log_bf_tfree_gr, 700.0))),
        "bf_tep_free_signed_over_gr": float(np.exp(min(log_bf_tfree_neg_gr, 700.0))),
        "tau_mean_days": tau_mean,
        "tau_p16_days": tau_p16,
        "tau_p84_days": tau_p84,
        "kappa_mean": alpha_mean,
        "kappa_p16": alpha_p16,
        "kappa_p84": alpha_p84,
        "posterior_tau_grid": p_tau,
        "posterior_kappa_grid": p_alpha,
    }


def _pack_scenarios(scenario_results, scenarios_cfg):
    return {
        k: {
            "note": scenarios_cfg[k]["note"],
            "sigma_mu_sys_days": scenario_results[k]["sigma_mu_sys_days"],
            "evidence": {
                "logZ_gr": scenario_results[k]["logZ_gr"],
                "logZ_tep_fixed": scenario_results[k]["logZ_tep_fixed"],
                "logZ_tep_free": scenario_results[k]["logZ_tep_free"],
                "logZ_tep_free_signed_negative": scenario_results[k]["logZ_tep_free_signed_negative"],
                "log_bf_tep_fixed_over_gr": scenario_results[k]["log_bf_tep_fixed_over_gr"],
                "log_bf_tep_free_over_gr": scenario_results[k]["log_bf_tep_free_over_gr"],
                "log_bf_tep_free_signed_over_gr": scenario_results[k]["log_bf_tep_free_signed_over_gr"],
                "bf_tep_fixed_over_gr": scenario_results[k]["bf_tep_fixed_over_gr"],
                "bf_tep_free_over_gr": scenario_results[k]["bf_tep_free_over_gr"],
                "bf_tep_free_signed_over_gr": scenario_results[k]["bf_tep_free_signed_over_gr"],
            },
            "posterior": {
                "tau_mean_days": scenario_results[k]["tau_mean_days"],
                "tau_p16_days": scenario_results[k]["tau_p16_days"],
                "tau_p84_days": scenario_results[k]["tau_p84_days"],
                "kappa_mean": scenario_results[k]["kappa_mean"],
                "kappa_p16": scenario_results[k]["kappa_p16"],
                "kappa_p84": scenario_results[k]["kappa_p84"],
            },
        }
        for k in scenario_results
    }


def main():
    print_status(f"STEP {STEP_NUM}: Bayesian GR vs TEP Comparison (Exact Shared-Obs Covariance)", "TITLE")

    step07_path = PROJECT_ROOT / "results" / "outputs" / "step_07_observed_vs_predicted.json"
    with open(step07_path) as f:
        s07 = json.load(f)

    models_all = s07["per_model_results"]
    models_blind7 = [m for m in models_all if m.get("blind", False)]

    sig_obs = float(s07["observed"]["err_days"])
    if "R_tep_prediction_days" in s07["tep_prediction"]:
        r_tep = float(s07["tep_prediction"]["R_tep_prediction_days"])
    else:
        r_tep = float(s07["tep_prediction"]["R_tep_alpha05_days"])
    r_unit = float(s07["tep_prediction"]["R_tep_unit_days_per_kappa"])

    # Midpoint cells cover eight prior standard deviations in each tail.
    # Zero is a cell boundary for the sign-restricted prior.
    tau_grid = (np.arange(1600) + 0.5) * 0.1
    kappa_grid = (np.arange(-1200, 1200) + 0.5) * 0.001

    scenarios = {
        "baseline": {
            "sigma_mu": 0.0,
            "tau_prior_scale": 20.0,
            "kappa_prior_scale": 0.15,
            "note": "Exact shared-observation covariance (sigma_obs=5.6 d) with zero common-mode bias (sigma_mu=0) and tau ~ HalfNormal(20 d).",
        },
        "sys_floor_5d": {
            "sigma_mu": 5.0,
            "tau_prior_scale": 20.0,
            "kappa_prior_scale": 0.15,
            "note": "Shared-observation covariance with +/-5 d common-mode systematic bias prior.",
        },
        "sys_floor_10d": {
            "sigma_mu": 10.0,
            "tau_prior_scale": 20.0,
            "kappa_prior_scale": 0.15,
            "note": "Shared-observation covariance with +/-10 d common-mode systematic bias prior.",
        },
        "unconstrained_bias_40d_sensitivity": {
            "sigma_mu": 40.0,
            "tau_prior_scale": 20.0,
            "kappa_prior_scale": 0.15,
            "note": "Broad +/-40 d common-mode bias prior (matches legacy v0.5 sensitivity control where common bias absorbs the signal).",
        },
    }

    def run_ensemble(models_list, label):
        deltas = np.array([m["delta_obs_minus_pred_days"] for m in models_list], dtype=float)
        sigmas = np.array([m["sigma_total_days"] for m in models_list], dtype=float)
        sig_mod = np.sqrt(np.maximum(sigmas ** 2 - sig_obs ** 2, 1.0))
        res_map = {}
        print_status(f"--- Ensemble: {label} (N={len(models_list)}) ---")
        for name, cfg in scenarios.items():
            res = evaluate_scenario_exact_cov(
                deltas, sig_mod, sig_obs, r_tep, r_unit,
                tau_grid, kappa_grid, cfg["tau_prior_scale"], cfg["kappa_prior_scale"],
                sigma_mu=cfg["sigma_mu"],
            )
            res_map[name] = res
            print_status(
                f"  [{name}] BF fixed/GR={res['bf_tep_fixed_over_gr']:.2f} | "
                f"BF free(2-sided)/GR={res['bf_tep_free_over_gr']:.2f} | "
                f"BF free(kappa<0)/GR={res['bf_tep_free_signed_over_gr']:.2f}"
            )
        # Continuous BF(sigma_mu) curve from 0 to 40 d
        smu_grid = np.linspace(0.0, 40.0, 21)
        curve = []
        for smu in smu_grid:
            r_c = evaluate_scenario_exact_cov(
                deltas, sig_mod, sig_obs, r_tep, r_unit,
                tau_grid, kappa_grid, 20.0, 0.15, sigma_mu=float(smu),
            )
            curve.append({
                "sigma_mu_days": float(smu),
                "bf_fixed_over_gr": r_c["bf_tep_fixed_over_gr"],
                "bf_free_2sided_over_gr": r_c["bf_tep_free_over_gr"],
                "bf_free_signed_over_gr": r_c["bf_tep_free_signed_over_gr"],
            })
        return res_map, curve

    res_all8, curve_all8 = run_ensemble(models_all, "All 8 models (incl. post-blind Schuldt+2024)")
    res_blind7, curve_blind7 = run_ensemble(models_blind7, "Primary 7 delay-blind models (excl. post-blind Schuldt+2024)")

    baseline = res_all8["baseline"]

    # Plot 3-panel figure including continuous BF(sigma_mu) prior sensitivity curve
    try:
        import matplotlib

        matplotlib.use("Agg")
        import matplotlib.pyplot as plt
        from scripts.utils.plot_style import set_pub_style, COLORS, save_fig

        set_pub_style()
        fig, axs = plt.subplots(1, 3, figsize=(13.5, 4.0))

        axs[0].plot(tau_grid, res_blind7["baseline"]["posterior_tau_grid"], lw=1.8, color=COLORS["tep"], label="7 delay-blind")
        axs[0].plot(tau_grid, baseline["posterior_tau_grid"], lw=1.4, ls="--", color=COLORS["gr"], label="All 8 models")
        axs[0].set_xlabel(r"$\tau$ (between-model dispersion, days)")
        axs[0].set_ylabel("Posterior density")
        axs[0].set_title("Hierarchical overdispersion")
        axs[0].legend(fontsize=8)

        axs[1].plot(kappa_grid, res_blind7["baseline"]["posterior_kappa_grid"], lw=1.8, color=COLORS["tep"], label="7 delay-blind")
        axs[1].plot(kappa_grid, baseline["posterior_kappa_grid"], lw=1.4, ls="--", color=COLORS["gr"], label="All 8 models")
        axs[1].axvline(-0.055, ls="--", lw=1.0, color=COLORS["observed"], label=r"Nominal $\kappa=-0.055$")
        axs[1].axvline(0.0, ls=":", lw=1.2, color=COLORS["red"], label="GR null (0)")
        axs[1].set_xlabel(r"$\kappa_{\rm lens}$")
        axs[1].set_ylabel("Posterior density")
        axs[1].set_title(r"Posterior $\kappa_{\rm lens}$")
        axs[1].legend(fontsize=7.5)

        smu_vals = [c["sigma_mu_days"] for c in curve_blind7]
        axs[2].plot(smu_vals, [c["bf_free_signed_over_gr"] for c in curve_blind7], lw=2.0, color=COLORS["tep"], label=r"7 delay-blind ($\kappa<0$)")
        axs[2].plot(smu_vals, [c["bf_fixed_over_gr"] for c in curve_blind7], lw=1.6, ls="-.", color=COLORS["tep"], alpha=0.8, label="7 delay-blind (fixed)")
        axs[2].plot(smu_vals, [c["bf_free_signed_over_gr"] for c in curve_all8], lw=1.6, ls="--", color=COLORS["gr"], label=r"All 8 ($\kappa<0$)")
        axs[2].plot(smu_vals, [c["bf_fixed_over_gr"] for c in curve_all8], lw=1.3, ls=":", color=COLORS["gr"], label="All 8 (fixed)")
        axs[2].axhline(1.0, color="gray", ls=":", lw=0.9)
        axs[2].set_yscale("log")
        axs[2].set_xlabel(r"Common-mode bias prior $\sigma_\mu$ [days]")
        axs[2].set_ylabel(r"Bayes factor $\mathrm{BF}_{\rm TEP/GR}$")
        axs[2].set_title(r"Prior sensitivity $\mathrm{BF}(\sigma_\mu)$")
        axs[2].legend(fontsize=7.5)

        fig.tight_layout()
        out_fig = PROJECT_ROOT / "results" / "figures" / f"step_{STEP_NUM}_bayes_comparison.png"
        save_fig(fig, out_fig)
        print_status(f"Figure saved to {out_fig}")
    except Exception as e:
        print_status(f"Plotting failed: {e}", "WARNING")
        out_fig = None

    out = {
        "step": STEP_NUM,
        "status": "success",
        "priors": {
            "covariance": "C(tau) = diag(sigma_model^2 + tau^2) + (sigma_obs^2 + sigma_mu^2) * 1 1^T (sigma_obs = 5.6 d shared)",
            "baseline": {
                "sigma_mu_sys_days": 0.0,
                "tau": "HalfNormal(20 d)",
                "alpha_two_sided": "Normal(0, 0.15) [GR-centered]",
                "alpha_signed_negative": "HalfNormal(0, 0.15) on kappa <= 0 [beta_A = -1 sign prediction]",
            },
            "sensitivity_ladder_sigma_mu_days": [0.0, 5.0, 10.0, 40.0],
            "quadrature": {
                "method": "midpoint",
                "tau_bounds_days": [0.0, 160.0],
                "tau_step_days": 0.1,
                "kappa_bounds": [-1.2, 1.2],
                "kappa_step": 0.001,
            },
        },
        "primary_delay_blind_7_models": {
            "n_models": len(models_blind7),
            "note": "Primary delay-blind ensemble excluding post-blind Schuldt+2024, consistent with Appendix A.3.",
            "scenarios": _pack_scenarios(res_blind7, scenarios),
            "continuous_sigma_mu_curve": curve_blind7,
        },
        "all_8_models_incl_post_blind": {
            "n_models": len(models_all),
            "note": "Full 8-model ensemble including supplementary post-blind Schuldt+2024.",
            "scenarios": _pack_scenarios(res_all8, scenarios),
            "continuous_sigma_mu_curve": curve_all8,
        },
        # Retain top-level 'scenarios' key pointing to all-8 for backwards schema compatibility
        "scenarios": _pack_scenarios(res_all8, scenarios),
        "figure": str(out_fig) if out_fig else None,
    }

    out_path = PROJECT_ROOT / "results" / "outputs" / f"step_{STEP_NUM}_bayes_model_comparison.json"
    with open(out_path, "w") as f:
        json.dump(out, f, indent=2, default=safe_json_default)

    print_status(f"Results saved to {out_path}")
    print_status(f"Step {STEP_NUM} complete.")


if __name__ == "__main__":
    main()
