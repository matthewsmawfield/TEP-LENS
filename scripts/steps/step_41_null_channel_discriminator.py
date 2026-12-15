#!/usr/bin/env python3
"""
TEP-LENS: Step 41 - Null-Channel Discriminator (TEP vs. generic modelling bias)

Purpose: Directly confront the strongest mundane alternative to the TEP
interpretation — that the same-sign blind-prediction residuals across SN
Refsdal, Encore, and H0pe reflect a *generic* lens-model bias (e.g. an
H0/mass-sheet-like fractional offset, or a constant additive offset) rather
than potential-dependent temporal shear.

Method: in the TEP-predicted-positive sign frame, fit the cross-system
observed residuals to four competing one-parameter (or zero-parameter)
models and compare via chi-squared and AIC:

  (N) Null            : r_i = 0                       (GR; no systematic)
  (K) Constant offset : r_i = k                       (additive model bias)
  (F) Uniform fraction: r_i = c * |dt|_i              (H0 / MSD-like rescaling)
  (T) TEP proxy       : r_i = alpha * s_i             (s_i = dR_i/dkappa_lens)

The discriminating question is whether the residual scales with the
TEP magnification-contrast sensitivity (model T) or merely with the delay
baseline (model F) / a constant (model K). This is the cross-system analogue
of a placebo test: model F/K carry NO potential-depth information, so if they
fit as well as T, the amplitude cannot distinguish the proxy from those
alternatives. The separate sign count is descriptive of the same data.

HONEST-REPORTING CONTRACT: this script reports whichever model the data
prefer, including outcomes that disfavour the TEP amplitude interpretation.
With only three system-level contrasts the comparison is weak; the value is (i) quantifying
the TEP-vs-bias degeneracy now, and (ii) providing the discriminator that
sharpens as more long-baseline systems are added.

Inputs : results/outputs/step_57_external_amplitude_crossvalidation.json
Outputs: results/outputs/step_41_null_channel_discriminator.json
"""

import json
import sys
from pathlib import Path

import numpy as np
from scipy import stats

PROJECT_ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(PROJECT_ROOT))
from scripts.utils.logger import print_status
from scripts.utils.tep_config import KAPPA_LENS

STEP_NUM = "41"


def safe_json_default(obj):
    if hasattr(obj, "item"):
        return obj.item()
    raise TypeError(f"Object of type {type(obj)} is not JSON serializable")


def fit_one_param(r, sigma, basis):
    """Weighted least-squares for r_i = theta * basis_i. Returns theta, chi2."""
    w = 1.0 / sigma**2
    theta = float(np.sum(w * basis * r) / np.sum(w * basis**2))
    chi2 = float(np.sum(w * (r - theta * basis) ** 2))
    return theta, chi2


def build_contrast(name, system):
    sensitivity = float(system["unit_sensitivity_days_per_kappa"])
    prediction = KAPPA_LENS * sensitivity
    residual = float(system["residual_days"])
    aligned = residual * np.sign(prediction)
    return {
        "label": name,
        "R_obs": residual,
        "sigma": float(system["residual_sigma_days"]),
        "R_tep_pred": prediction,
        "baseline": abs(float(system["observed_delay_days"])),
        "r_aligned": float(aligned),
        "pred_aligned": abs(prediction),
        "sign_match": bool(aligned > 0),
        "unit_sensitivity_days_per_kappa": abs(sensitivity),
    }


def main():
    print_status(f"STEP {STEP_NUM}: Null-Channel Discriminator (TEP vs generic bias)", "TITLE")

    s57_path = PROJECT_ROOT / "results" / "outputs" / "step_57_external_amplitude_crossvalidation.json"
    with s57_path.open() as f:
        systems = json.load(f)["systems"]
    contrasts = [build_contrast(name, system) for name, system in systems.items()]

    labels = [c["label"] for c in contrasts]
    r = np.array([c["r_aligned"] for c in contrasts])
    sigma = np.array([c["sigma"] for c in contrasts])
    dts = np.array([c["baseline"] for c in contrasts])
    s_tep = np.array([c["unit_sensitivity_days_per_kappa"] for c in contrasts])

    print_status(f"Contrasts: {labels}")
    print_status(f"r_aligned (TEP+ frame): {np.round(r,2).tolist()}")
    print_status(f"sigma:                  {np.round(sigma,2).tolist()}")

    n = len(r)
    w = 1.0 / sigma**2

    # Model N: null
    chi2_N = float(np.sum(w * r**2)); k_N = 0
    # Model K: constant offset
    k_const = float(np.sum(w * r) / np.sum(w)); chi2_K = float(np.sum(w * (r - k_const) ** 2)); k_K = 1
    # Model F: uniform fractional (H0/MSD-like)
    c_frac, chi2_F = fit_one_param(r, sigma, dts); k_F = 1
    # Model T: TEP proxy
    alpha_fit, chi2_T = fit_one_param(r, sigma, s_tep); k_T = 1

    def aic(chi2, k):
        return chi2 + 2 * k

    models = {
        "null_GR":            {"params": k_N, "chi2": chi2_N, "aic": aic(chi2_N, k_N),
                               "best_fit": {}},
        "constant_offset":    {"params": k_K, "chi2": chi2_K, "aic": aic(chi2_K, k_K),
                               "best_fit": {"k_days": k_const}},
        "uniform_fractional": {"params": k_F, "chi2": chi2_F, "aic": aic(chi2_F, k_F),
                               "best_fit": {"c_fractional": c_frac,
                                            "note": "r_i = c*|dt|_i; H0/mass-sheet-like rescaling, no potential-depth info"}},
        "tep_proxy":          {"params": k_T, "chi2": chi2_T, "aic": aic(chi2_T, k_T),
                               "best_fit": {"kappa_fit": np.sign(KAPPA_LENS) * alpha_fit,
                                            "kappa_lens_ref": KAPPA_LENS,
                                            "normalisation": "direct upstream dR/dkappa"}},
    }
    aic_min = min(m["aic"] for m in models.values())
    for name, m in models.items():
        m["delta_aic"] = float(m["aic"] - aic_min)

    ranked = sorted(models.items(), key=lambda kv: kv[1]["aic"])
    best_name = ranked[0][0]

    print_status("\nModel comparison (lower AIC = preferred):")
    for name, m in ranked:
        print_status(f"  {name:20s} chi2={m['chi2']:6.2f} (dof={n-m['params']})  "
                     f"AIC={m['aic']:6.2f}  dAIC={m['delta_aic']:5.2f}")

    # Amplitude-excess diagnostic: observed / TEP-predicted per contrast.
    excess = []
    for c in contrasts:
        ratio = c["r_aligned"] / c["pred_aligned"] if c["pred_aligned"] != 0 else float("nan")
        excess.append({"label": c["label"], "r_obs_aligned": c["r_aligned"],
                       "r_tep_pred_aligned": c["pred_aligned"], "obs_over_pred": ratio})
    print_status("\nAmplitude-excess (obs / TEP-pred) per contrast:")
    for e in excess:
        print_status(f"  {e['label']:10s} obs/pred = {e['obs_over_pred']:.1f}")

    # System-level sign test uses the same data as the amplitude comparison.
    n_match = int(np.sum([c["sign_match"] for c in contrasts]))
    p_sign = float(stats.binomtest(n_match, n, 0.5, alternative="greater").pvalue)

    interpretation = []
    if models["uniform_fractional"]["aic"] <= models["tep_proxy"]["aic"]:
        interpretation.append(
            "AMPLITUDE NOT TEP-PROBATIVE: a uniform fractional (H0/mass-sheet-like) "
            "offset fits the cross-system residual magnitudes at least as well as the "
            "TEP magnification proxy. At nominal coupling the proxy under-predicts "
            "the Encore/H0pe residual magnitudes, "
            "so amplitude cannot distinguish TEP from a generic baseline-scaling bias.")
    else:
        interpretation.append(
            "TEP proxy is the AIC-preferred amplitude model across contrasts.")
    interpretation.append(
        f"Sign channel: {n_match}/{n} contrasts match the TEP-predicted direction "
        f"(one-sided binomial p = {p_sign:.3f}, conditional on independent fair system signs). "
        "This describes the same data as the amplitude comparison; it is not independent evidence.")
    interpretation.append(
        "With only %d contrasts this discriminator is weak; it sharpens as additional "
        "independent long-baseline systems are added (the same N that drives the "
        "Stouffer projection in Step 37)." % n)

    headline = (
        f"Cross-system discriminator (n={n}): AIC-preferred amplitude model = '{best_name}'. "
        f"TEP proxy dAIC = {models['tep_proxy']['delta_aic']:.2f}, "
        f"uniform-fractional dAIC = {models['uniform_fractional']['delta_aic']:.2f}. "
        f"Sign match {n_match}/{n} (p={p_sign:.3f}). "
        "One primary contrast per supernova; signs and amplitudes describe the same data."
    )
    print_status("\n" + headline)

    results = {
        "step": STEP_NUM,
        "status": "success",
        "description": (
            "Cross-system discriminator separating the TEP magnification proxy from "
            "generic lens-model bias models (null, constant offset, uniform fractional "
            "H0/MSD-like). Amplitude vs sign decomposition."),
        "kappa_lens_ref": KAPPA_LENS,
        "contrasts": contrasts,
        "model_comparison": models,
        "aic_preferred_model": best_name,
        "amplitude_excess": excess,
        "sign_channel": {"n_match": n_match, "n_total": n, "p_one_sided": p_sign},
        "interpretation": interpretation,
        "headline": headline,
    }

    out_dir = PROJECT_ROOT / "results" / "outputs"
    out_dir.mkdir(parents=True, exist_ok=True)
    out_path = out_dir / f"step_{STEP_NUM}_null_channel_discriminator.json"
    with open(out_path, "w") as f:
        json.dump(results, f, indent=2, default=safe_json_default)
    print_status(f"\nResults saved to {out_path}")
    print_status(f"Step {STEP_NUM} complete.")


if __name__ == "__main__":
    main()
