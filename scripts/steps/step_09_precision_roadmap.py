#!/usr/bin/env python3
"""
TEP-LENS: Step 09 - Precision Roadmap (Shared-Observation Covariance)

Simulates the statistical significance of the TEP vs GR test on SN Refsdal as
lens modeling uncertainties shrink, PROPERLY propagating the irreducible shared
measurement uncertainty sigma_obs = 5.6 d of the single observed SX-S1 delay:

    sigma_mean(sigma_model) = sqrt(sigma_obs^2 + sigma_model^2 / N_models)

Evaluated on TWO signal amplitudes:
  1. Nominal illustrative proxy scale R_nom = 14.54 d (kappa = -0.055):
     Single-system significance is bounded above by R_nom / sigma_obs = 2.60 sigma
     even for perfect models (sigma_model -> 0), giving Z = 1.96 sigma at
     sigma_model = 13.7 d and Z = 2.31 sigma at sigma_model = 8.2 d. Reaching
     3-sigma or 5-sigma at this amplitude requires multi-system combination
     (N_sys >= 2 for 3-sigma, N_sys >= 5 for 5-sigma at sigma_model = 5 d).
  2. Observed Refsdal ensemble mean residual R_obs = 30.1 d:
     Single-system ceiling is R_obs / sigma_obs = 5.37 sigma, crossing 3-sigma
     at sigma_model <= 23.5 d and 5-sigma at sigma_model <= 6.2 d.

Outputs:
  - results/outputs/step_09_precision_roadmap.json
  - results/figures/step_09_precision_roadmap.png
"""

import json
import sys
from pathlib import Path
import numpy as np
from scipy import stats

PROJECT_ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(PROJECT_ROOT))
from scripts.utils.logger import print_status

STEP_NUM = "09"


def safe_json_default(obj):
    if hasattr(obj, "item"):
        return obj.item()
    raise TypeError(f"Object of type {type(obj)} is not JSON serializable")


def sigma_model_for_z(signal_days: float, target_z: float, sigma_obs: float, n_models: int):
    """Exact per-model sigma_model threshold including shared sigma_obs, or None if ceiling < target_z."""
    req_var_mean = (signal_days / target_z) ** 2
    rem = req_var_mean - sigma_obs ** 2
    if rem <= 0.0:
        return None
    return float(np.sqrt(n_models * rem))


def main():
    print_status(f"STEP {STEP_NUM}: Precision Roadmap Simulation (Shared-Obs Covariance)", "TITLE")

    step03_path = PROJECT_ROOT / "results" / "outputs" / "step_03_tep_closure.json"
    step07_path = PROJECT_ROOT / "results" / "outputs" / "step_07_observed_vs_predicted.json"
    with open(step03_path) as f:
        s03 = json.load(f)
    with open(step07_path) as f:
        s07 = json.load(f)

    R_nom = abs(float(s03["tep_predicted_discrepancies"]["S1_S4_SX"]["tep_gr_discrepancy_days"]))
    R_obs = float(s07["weighted_mean_residual"]["R_obs_days"])
    sigma_obs = float(s07["observed"]["err_days"])  # 5.6 d shared across all lens models
    current_sigma_R = float(s07["weighted_mean_residual"]["sigma_days"])
    n_models = 8

    sigma_models = np.logspace(0.3, 1.8, 50)
    results_list = []
    for sigma in sigma_models:
        sigma_mean = float(np.sqrt(sigma_obs ** 2 + (sigma ** 2) / n_models))
        z_nom = float(R_nom / sigma_mean)
        z_obs = float(R_obs / sigma_mean)
        sigma_tot_single = float(np.sqrt(sigma_obs ** 2 + sigma ** 2))
        p_pos = float(stats.norm.sf(0, loc=R_nom, scale=sigma_tot_single))
        results_list.append({
            "sigma_model_days": float(sigma),
            "sigma_mean_with_shared_obs_days": sigma_mean,
            "expected_z_nominal_14p5d": z_nom,
            "expected_z_observed_30p1d": z_obs,
            "p_positive_per_model": p_pos,
        })

    # Shared-observation ceilings (sigma_model -> 0)
    ceil_nom = float(R_nom / sigma_obs)
    ceil_obs = float(R_obs / sigma_obs)

    # Diagnostic check at legacy model thresholds (13.7 d and 8.2 d)
    z_nom_at_13p7 = float(R_nom / np.sqrt(sigma_obs ** 2 + 13.7 ** 2 / n_models))
    z_nom_at_8p2 = float(R_nom / np.sqrt(sigma_obs ** 2 + 8.2 ** 2 / n_models))

    # Thresholds for observed amplitude R_obs = 30.1 d on SN Refsdal alone
    obs_3sig = sigma_model_for_z(R_obs, 3.0, sigma_obs, n_models)
    obs_5sig = sigma_model_for_z(R_obs, 5.0, sigma_obs, n_models)

    # Multi-system requirements at nominal R_nom = 14.54 d with sigma_obs = 5.6 d and sigma_model = 5.0 d
    sigma_per_sys_5d = float(np.sqrt(sigma_obs ** 2 + 5.0 ** 2 / n_models))
    n_sys_3sig_nom = int(np.ceil((3.0 * sigma_per_sys_5d / R_nom) ** 2))
    n_sys_5sig_nom = int(np.ceil((5.0 * sigma_per_sys_5d / R_nom) ** 2))

    print_status(f"Shared measurement error: sigma_obs = {sigma_obs:.1f} d (N_models = {n_models})")
    print_status(f"Nominal R = {R_nom:.2f} d: single-system ceiling = {ceil_nom:.2f} sigma "
                 f"(Z = {z_nom_at_13p7:.2f} at 13.7 d, {z_nom_at_8p2:.2f} at 8.2 d)")
    print_status(f"  Multi-system (sigma_model=5 d): N_sys >= {n_sys_3sig_nom} for 3 sigma, >= {n_sys_5sig_nom} for 5 sigma")
    print_status(f"Observed R = {R_obs:.2f} d: single-system ceiling = {ceil_obs:.2f} sigma "
                 f"(3 sigma at sigma_model <= {obs_3sig:.1f} d, 5 sigma at sigma_model <= {obs_5sig:.1f} d)")

    # Plot both curves with shared-observation ceilings
    try:
        import matplotlib

        matplotlib.use("Agg")
        import matplotlib.pyplot as plt
        from scripts.utils.plot_style import set_pub_style, COLORS, FIG_SIZE

        set_pub_style()
        fig, ax1 = plt.subplots(figsize=FIG_SIZE)

        xs = [r["sigma_model_days"] for r in results_list]
        ax1.plot(xs, [r["expected_z_observed_30p1d"] for r in results_list],
                 color=COLORS["tep"], lw=2.2, label=rf"Observed amplitude ($\mathcal{{R}}={R_obs:.1f}$ d; ceiling {ceil_obs:.2f}$\sigma$)")
        ax1.plot(xs, [r["expected_z_nominal_14p5d"] for r in results_list],
                 color=COLORS["accent"], lw=2.0, ls="--", label=rf"Nominal proxy ($\mathcal{{R}}={R_nom:.1f}$ d; ceiling {ceil_nom:.2f}$\sigma$)")

        ax1.axhline(3.0, color="black", ls="--", alpha=0.45)
        ax1.axhline(5.0, color="black", ls=":", alpha=0.45)
        ax1.axhline(ceil_nom, color=COLORS["accent"], ls=":", alpha=0.45)

        ax1.set_xlabel(r"Per-Model Uncertainty $\sigma_{\rm model}$ [days]")
        ax1.set_ylabel(r"Single-System Significance $Z$ (incl. shared $\sigma_{\rm obs}=5.6$ d)")
        ax1.set_xlim(65, 2)
        ax1.set_ylim(0, 6.2)
        ax1.set_title("SN Refsdal Precision Roadmap (Shared-Observation Covariance)")
        ax1.legend(fontsize=8.5, loc="upper left")

        out_dir = PROJECT_ROOT / "results" / "figures"
        out_dir.mkdir(exist_ok=True, parents=True)
        out_fig = out_dir / f"step_{STEP_NUM}_precision_roadmap.png"
        fig.savefig(out_fig, bbox_inches="tight")
        plt.close(fig)
        print_status(f"Figure saved to {out_fig}")
    except Exception as e:
        print_status(f"Failed to plot: {e}")

    out_json = PROJECT_ROOT / "results" / "outputs" / f"step_{STEP_NUM}_precision_roadmap.json"
    with open(out_json, "w") as f:
        json.dump({
            "step": STEP_NUM,
            "status": "success",
            "R_tep_nominal_days": R_nom,
            "R_obs_weighted_days": R_obs,
            "sigma_obs_shared_days": sigma_obs,
            "n_models": n_models,
            "single_system_shared_obs_ceilings": {
                "nominal_14p54d_max_z_perfect_model": ceil_nom,
                "observed_30p1d_max_z_perfect_model": ceil_obs,
                "nominal_z_at_sigma_model_13p7d": z_nom_at_13p7,
                "nominal_z_at_sigma_model_8p2d": z_nom_at_8p2,
            },
            "thresholds_with_shared_obs": {
                "nominal_14p54d_3sigma_days": None,
                "nominal_14p54d_5sigma_days": None,
                "nominal_note": (
                    f"With shared sigma_obs = {sigma_obs:.1f} d, a single-system {R_nom:.2f} d shift "
                    f"caps at {ceil_nom:.2f} sigma even for zero model error; reaching 3 sigma (5 sigma) "
                    f"requires N_sys >= {n_sys_3sig_nom} (>= {n_sys_5sig_nom}) Refsdal-like systems at sigma_model = 5 d."
                ),
                "observed_30p1d_3sigma_days": obs_3sig,
                "observed_30p1d_5sigma_days": obs_5sig,
            },
            "multi_system_at_nominal_14p54d_sigma_model_5d": {
                "sigma_per_system_days": sigma_per_sys_5d,
                "n_systems_for_3sigma": n_sys_3sig_nom,
                "n_systems_for_5sigma": n_sys_5sig_nom,
            },
            "falsification": {
                "current_precision": {
                    "sigma_R_obs_days": current_sigma_R,
                    "tep_excluded_2sigma_if_abs_residual_deviation_gt_days": 2.0 * current_sigma_R,
                    "tep_excluded_3sigma_if_abs_residual_deviation_gt_days": 3.0 * current_sigma_R,
                },
            },
            "data": results_list,
        }, f, indent=2, default=safe_json_default)
    print_status(f"Results saved to {out_json}")
    print_status(f"Step {STEP_NUM} complete.")


if __name__ == "__main__":
    main()
