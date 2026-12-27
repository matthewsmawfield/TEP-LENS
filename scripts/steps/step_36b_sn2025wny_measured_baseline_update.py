#!/usr/bin/env python3
"""
TEP-LENS: Step 36b - SN 2025wny post-measurement update (measured A-D baseline)

Step 36 is the prospective forecast and is left unchanged. It assumed the post-hoc
Witt-Wynne geometric baseline (~175 d, modelled as U(140, 210)). The SN 2025wny
time delays are now published (August 2026):
  - Townsend et al. 2026, arXiv:2608.28427 (photometric) and Johansson et al. 2026,
    arXiv:2608.28416 (spectroscopic)
  - Lens modelling and cosmography (Paper V), arXiv:2608.28430, Table 6:
      dt_AB = -10.4 +/- 1.7 d, dt_AC = 0.8 +/- 2.1 d, dt_AD = -65.7 +/- 3.5 d,
      H0 = 66.7 (+7.6/-6.3) km/s/Mpc (fiducial isothermal, filter-marginalized)
This step re-evaluates the same proxy-model Monte Carlo with the measured A-D baseline
(all other priors and the Step 07 calibrated coupling unchanged), and compares the
predicted residual with the current lens-model precision on that baseline.
Output: results/outputs/step_36b_sn2025wny_measured_baseline_update.json
"""
import json
from pathlib import Path
import numpy as np

ROOT = Path(__file__).resolve().parents[2]
OUT = ROOT / "results" / "outputs" / "step_36b_sn2025wny_measured_baseline_update.json"

def main():
    rng = np.random.default_rng(42)
    n = 100000
    s07 = json.load(open(ROOT / "results" / "outputs" / "step_07_observed_vs_predicted.json"))
    with (ROOT / "data" / "raw" / "sn_lensing" / "lensed_sn_catalog.json").open() as f:
        sn = json.load(f)["sn_2025wny"]
    measured = sn["time_delays_days"]["measured"]
    delay_ad = abs(measured["dt_AD"]["value"])
    delay_ad_err = measured["dt_AD"]["err"]
    bai = s07["bootstrap_kappa_inference"]
    k_mean = float(bai["kappa_mean"]); k_sig = float(bai.get("sigma_kappa_analytical", bai["kappa_std"]))
    mu_b = rng.uniform(15.0, 80.0, n); mu_f = rng.uniform(2.0, 15.0, n)
    mu_m1 = mu_f + rng.uniform(0, 1, n) * (mu_b - mu_f); mu_m2 = mu_f + rng.uniform(0, 1, n) * (mu_b - mu_f)
    mu_mean = (mu_b + mu_m1 + mu_m2 + mu_f) / 4.0
    dt = np.abs(rng.normal(delay_ad, delay_ad_err, n))
    kap = rng.normal(k_mean, k_sig, n)
    dgam = kap * (np.log10(mu_b / mu_mean) - np.log10(mu_f / mu_mean))
    R = np.abs(dgam * dt * rng.uniform(0.6, 1.0, n))
    p = {f"p{q}": float(np.percentile(R, q)) for q in (16, 50, 84, 95)}
    # current lens-model precision on the A-D baseline from the H0 posterior width
    frac = 0.5 * (7.6 + 6.3) / 66.7
    sigma_model = frac * delay_ad

    # Cosmographic H0 direction & shift under the proxy delay residual:
    # In strong-lensing cosmography H0_inferred ~ 1 / dt_obs; a positive TEP
    # delay residual delta_t_TEP > 0 lengthens the observed baseline and biases
    # a standard GR lens model toward a lower inferred H0 (just as in SN Refsdal:
    # 66.6 -> 69.3 km/s/Mpc). Mörtsell et al. (2026) obtain H0_GR = 66.7 (+7.6/-6.3),
    # sitting below the local Cepheid ladder (73.0) and within 0.194 sigma (asymmetric
    # upper error +7.6) of TEP's zero-parameter cosmic root H0 = 68.175 km/s/Mpc
    # (Paper 18 Step 21); correcting the 65.7 d baseline by the median +4.37 d proxy
    # residual shifts H0 to 71.5.
    h0_gr = 66.7
    h0_gr_err_plus = 7.6
    h0_gr_err_minus = 6.3
    h0_tep_root = 68.175
    h0_tep_corrected_p50 = float(h0_gr * delay_ad / (delay_ad - p["p50"]))
    h0_tep_corrected_p16 = float(h0_gr * delay_ad / (delay_ad - p["p16"]))
    h0_tep_corrected_p84 = float(h0_gr * delay_ad / (delay_ad - p["p84"]))

    # Action-level self-consistent two-branch Einstein-ring closure for SN 2025wny
    # (z_l = 0.376, z_s = 2.0151; two-deflector G1 theta_E1 = 1.60", G2 theta_E2 = 0.75"):
    # Solves f_b * (1 + 2 * y_tb(q_b)) = 1 exactly for both 3-D spherical SIS deprojection
    # (g_tot = 2 G Sigma_crit) and 2-D thin-sheet projection (g_tot = pi G Sigma_crit).
    import sys
    sys.path.insert(0, str(ROOT))
    from core import constants as tep_const

    G_si = tep_const.G_NEWTON
    c_si = tep_const.C_LIGHT
    M_sun = 1.98847e30
    kpc_m = 3.085677581491367e19
    Mpc_m = tep_const.MPC_TO_M
    H0_si = h0_tep_root * 1e3 / Mpc_m
    g_t_si = tep_const.G_T_TRANSITION
    k_tb = 4.0 * np.sqrt(2.0) * abs(tep_const.BETA_A) * g_t_si / 1.2e-10
    Om0 = 0.3026

    def _dc(z):
        zz = np.linspace(0.0, z, 20000)
        return (c_si / H0_si) * float(np.trapezoid(1.0 / np.sqrt(Om0 * (1.0 + zz) ** 3 + (1.0 - Om0)), zz))

    Dl = _dc(0.376) / 1.376
    Ds = _dc(2.0151) / 3.0151
    Dls = (_dc(2.0151) - _dc(0.376)) / 3.0151
    sigma_crit = (c_si ** 2 / (4.0 * np.pi * G_si)) * Ds / (Dl * Dls)
    theta_E1_rad = 1.60 * (np.pi / (180.0 * 3600.0))
    R_E1_m = Dl * theta_E1_rad
    M_E1_2d_msun = float(np.pi * R_E1_m ** 2 * sigma_crit / M_sun)
    M_E1_3d_msun = float((2.0 / np.pi) * M_E1_2d_msun)

    def _solve_y_tb(q_val):
        y_val = 1.0
        c1 = k_tb / np.sqrt(2.0)
        for _ in range(50):
            f_v = c1 * q_val * y_val ** 2 + (q_val ** 2) * (y_val ** 3) - 1.0
            fp_v = 2.0 * c1 * q_val * y_val + 3.0 * (q_val ** 2) * (y_val ** 2)
            y_val -= f_v / fp_v
        return float(y_val)

    def _solve_closure_root(g_tot_eff):
        lo, hi = 1e-20, g_tot_eff
        for _ in range(80):
            mid = np.sqrt(lo * hi)
            if mid * (1.0 + 2.0 * _solve_y_tb(mid / g_t_si)) >= g_tot_eff:
                hi = mid
            else:
                lo = mid
        g_b = float(np.sqrt(lo * hi))
        q_val = float(g_b / g_t_si)
        y_val = _solve_y_tb(q_val)
        fb_star = float(g_b / g_tot_eff)
        return {
            "f_b_self_consistent": fb_star,
            "q_gb_over_gt": q_val,
            "y_two_branch": y_val,
            "M_tot_over_M_b_2x": float(1.0 + 2.0 * y_val),
            "apparent_dark_matter_fraction_inside_R_E": float(1.0 - fb_star),
            "closure_check_fb_times_1_plus_2y": float(fb_star * (1.0 + 2.0 * y_val)),
        }

    einstein_ring_benchmarks = {
        "spherical_3d_sis_closure_root": _solve_closure_root(2.0 * G_si * sigma_crit),
        "thin_sheet_2d_closure_root": _solve_closure_root(np.pi * G_si * sigma_crit),
    }

    # Shared-observation precision ceiling on SN 2025wny alone:
    # Even with sigma_model -> 0, irreducible timing error sigma_obs = 3.5 d caps single-system SNR!
    single_sys_snr_ceiling = float(p["p50"] / delay_ad_err)
    req_sigma_total_3sig = float(p["p50"] / 3.0)
    req_sigma_total_5sig = float(p["p50"] / 5.0)

    out = {
        "step": "36b",
        "inputs": {"dt_AD_days": [measured["dt_AD"]["value"], delay_ad_err],
                   "dt_AB_days": [measured["dt_AB"]["value"], measured["dt_AB"]["err"]],
                   "dt_AC_days": [measured["dt_AC"]["value"], measured["dt_AC"]["err"]],
                   "dt_AE_days_spec": [measured["dt_AE"]["value"], measured["dt_AE"]["err"]],
                   "resolved_images_space_data": ["A", "B", "C", "D", "E"],
                   "z_sn_space": 2.0151,
                   "z_deflectors": [0.3755, 0.3766],
                   "theta_E_two_deflectors_arcsec": [1.6, 0.75],
                   "H0_lens_model_isothermal": [66.7, 7.6, 6.3],
                   "H0_lens_model_free_slope": [70.8, 8.2, 6.1],
                   "H0_lens_model": [66.7, 7.6, 6.3], "kappa_calibrated_step07": [k_mean, k_sig],
                   "sources": ["arXiv:2608.28413", "arXiv:2608.28416", "arXiv:2608.28427", "arXiv:2608.28430"]},
        "forecast_step36_premise_baseline_days": [140.0, 210.0],
        "predicted_residual_days_measured_baseline": p,
        "current_lens_model_fractional_precision": frac,
        "current_sigma_model_days_on_AD": sigma_model,
        "required_sigma_total_days_including_obs": {
            "3sigma_median": req_sigma_total_3sig,
            "5sigma_median": req_sigma_total_5sig,
            "current_sigma_obs_AD_days": delay_ad_err,
            "single_system_snr_ceiling_perfect_model": single_sys_snr_ceiling,
            "note": (
                "With fixed sigma_obs = 3.5 d on AD, even a zero-error lens model reaches at most "
                f"{single_sys_snr_ceiling:.2f} sigma at the median +4.37 d proxy residual; a 3-sigma test "
                "requires combined sigma_tot = sqrt(sigma_obs^2 + sigma_model^2) <= 1.46 d or multi-system stacking."
            ),
        },
        "cosmographic_h0_implication": {
            "H0_GR_inferred_km_s_Mpc": h0_gr,
            "H0_GR_err_plus_minus_km_s_Mpc": [h0_gr_err_plus, h0_gr_err_minus],
            "H0_TEP_zero_param_cosmic_root_km_s_Mpc": h0_tep_root,
            "tension_vs_TEP_cosmic_root_sigma": float(abs(h0_gr - h0_tep_root) / h0_gr_err_plus),
            "H0_TEP_proxy_corrected_p50_km_s_Mpc": h0_tep_corrected_p50,
            "H0_TEP_proxy_corrected_p16_p84_km_s_Mpc": [h0_tep_corrected_p16, h0_tep_corrected_p84],
        },
        "two_branch_einstein_ring_screening": {
            "theta_E1_arcsec": 1.60,
            "R_E1_kpc": float(R_E1_m / kpc_m),
            "M_E1_2D_enclosed_Msun": M_E1_2d_msun,
            "M_E1_3D_SIS_enclosed_Msun": M_E1_3d_msun,
            "self_consistent_closure_roots": einstein_ring_benchmarks,
        },
        "status": ("open: predicted residual is below the current lens-model precision on the "
                   "measured A-D baseline; neither confirmed nor excluded"),
    }
    OUT.write_text(json.dumps(out, indent=1))
    print(json.dumps(out, indent=1))

if __name__ == "__main__":
    main()
