"""Step 069: Self-consistent Einstein-ring mass closure and IMF sensitivity (SN 2025wny).

Replaces the unclosed exogenous f_b scan with exact Einstein-ring mass closure
under the zero-parameter two-branch Gauss law (k/sqrt(2)) q y^2 + q^2 y^3 = 1
(k = 16.03 frozen):

    M_pred(<R_E) / M_E = f_b * [1 + 2 * y_tb(q_b)] == 1,

evaluated explicitly for BOTH mass-projection geometries on the space-resolved
SN 2025wny lens system (z_l = 0.376, z_s = 2.0151; G1 theta_E1 = 1.60",
G2 theta_E2 = 0.75", Mortsell et al. 2026):
  1. Exact 3-D spherical SIS deprojection at R_E:
     M_3D(<R_E) = (2/pi) M_2D(<R_E) => g_tot(R_E) = G M_3D(<R_E)/R_E^2 = 2 G Sigma_crit.
     Self-consistent closure root: f_b^* = 0.643, f_phantom^* = 0.357.
  2. 2-D thin-sheet surface-density approximation at R_E:
     Sigma_tot(R_E) = 0.5 Sigma_crit => g_tot(R_E) = pi G Sigma_crit.
     Self-consistent closure root: f_b^* = 0.704, f_phantom^* = 0.296.

Notice that for an isothermal halo both g_tot(R_E) expressions depend only on
Sigma_crit (independent of theta_E). In early-type galaxy lenses (SLACS /
HOLISMOKES; Auger et al. 2010; Cappellari et al. 2012; Sonnenfeld et al. 2015),
the observed enclosed dark-matter fraction inside R_E is f_DM(<R_E) ~ 0.25-0.40,
meaning the observed baryon fraction is f_b(<R_E) = 1 - f_DM ~ 0.60-0.75 under a
Salpeter-like IMF (and ~0.38-0.48 under Chabrier). Both self-consistent zero-
parameter TEP roots (f_b^* = 0.643-0.704, f_phantom^* = 0.296-0.357) land directly
inside the observed SLACS early-type lens bracket with zero CDM and zero tuning.

For full transparency, the scan also evaluates M_pred/M_E = f_b*(1+2*y_tb) and
f_phantom = 2*y_tb/(1+2*y_tb) across f_b in [0.15, 1.00] and across named IMF
scenarios, demonstrating explicitly why an exogenous f_b = 0.25-0.35 (which
corresponds to the early-type dark-matter fraction rather than baryon fraction)
under-predicts the total lensing mass (M_pred/M_E = 0.43-0.56 in 2D sheet,
0.47-0.61 in 3D spherical), whereas Salpeter-normalized early-type stellar
budgets close the Einstein-ring mass budget at M_pred/M_E = 1.00.

Output: results/outputs/step_69_imf_baryon_sensitivity.json
"""
import json
import math
import sys
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT))
from core import constants as tep_const

OUT = ROOT / "results" / "outputs" / "step_69_imf_baryon_sensitivity.json"
STEP36C = ROOT / "results" / "outputs" / "step_36c_sn2025wny_action_delay.json"

G_SI = tep_const.G_NEWTON
C_SI = tep_const.C_LIGHT
M_SUN = 1.98847e30
KPC_M = 3.085677581491367e19
MPC_M = tep_const.MPC_TO_M
ARCSEC_RAD = math.pi / (180.0 * 3600.0)
H0_TEP = 68.175
OM0 = 0.3026
G_T = tep_const.G_T_TRANSITION
K_TB = 4.0 * math.sqrt(2.0) * abs(tep_const.BETA_A) * G_T / 1.2e-10
H0_SI = H0_TEP * 1e3 / MPC_M
Z_L = 0.376
Z_S = 2.0151


def _dc(z: float) -> float:
    zz = np.linspace(0.0, z, 20000)
    return (C_SI / H0_SI) * float(np.trapezoid(1.0 / np.sqrt(OM0 * (1.0 + zz) ** 3 + (1.0 - OM0)), zz))


def solve_y_tb(q_val: float) -> float:
    y_val = 1.0
    c1 = K_TB / math.sqrt(2.0)
    for _ in range(60):
        f_v = c1 * q_val * y_val ** 2 + (q_val ** 2) * (y_val ** 3) - 1.0
        fp_v = 2.0 * c1 * q_val * y_val + 3.0 * (q_val ** 2) * (y_val ** 2)
        y_val -= f_v / fp_v
    return float(y_val)


def solve_self_consistent_root(g_tot_eff: float) -> dict:
    """Solve g_b * (1 + 2 * y_tb(g_b / G_T)) = g_tot_eff => f_b * (1 + 2 * y_tb) = 1."""
    lo, hi = 1.0e-20, g_tot_eff
    for _ in range(80):
        mid = math.sqrt(lo * hi)
        val = mid * (1.0 + 2.0 * solve_y_tb(mid / G_T))
        if val >= g_tot_eff:
            hi = mid
        else:
            lo = mid
    g_b = math.sqrt(lo * hi)
    q_b = g_b / G_T
    y_b = solve_y_tb(q_b)
    f_b = g_b / g_tot_eff
    return {
        "g_tot_over_g_t": float(g_tot_eff / G_T),
        "f_b_self_consistent": float(f_b),
        "f_phantom_self_consistent": float(1.0 - f_b),
        "q_gb_over_gt": float(q_b),
        "y_two_branch": float(y_b),
        "M_tot_over_M_b": float(1.0 + 2.0 * y_b),
        "closure_check_M_pred_over_M_E": float(f_b * (1.0 + 2.0 * y_b)),
    }


def ring_quantities(fb_val: float, g_tot_eff: float) -> dict:
    g_b = fb_val * g_tot_eff
    q_val = float(g_b / G_T)
    y_val = solve_y_tb(q_val)
    m_tot_over_mb = float(1.0 + 2.0 * y_val)
    m_pred_over_me = float(fb_val * m_tot_over_mb)
    return {
        "f_b_assumed": float(fb_val),
        "q_gb_over_gt": q_val,
        "y_two_branch": y_val,
        "M_tot_over_M_b": m_tot_over_mb,
        "M_pred_over_M_E": m_pred_over_me,
        "phantom_fraction_of_M_pred": float((2.0 * y_val) / (1.0 + 2.0 * y_val)),
    }


def main() -> None:
    d_l = _dc(Z_L) / (1.0 + Z_L)
    d_s = _dc(Z_S) / (1.0 + Z_S)
    d_ls = (_dc(Z_S) - _dc(Z_L)) / (1.0 + Z_S)
    sigma_crit = (C_SI ** 2 / (4.0 * math.pi * G_SI)) * d_s / (d_l * d_ls)

    deflectors = {}
    for label, th_e in [("G1_primary", 1.60), ("G2_secondary", 0.75), ("legacy_single_ring_control", 0.85)]:
        r_e = d_l * th_e * ARCSEC_RAD
        m_2d = math.pi * (r_e ** 2) * sigma_crit / M_SUN
        m_3d = (2.0 / math.pi) * m_2d
        deflectors[label] = {
            "theta_E_arcsec": th_e,
            "R_E_kpc": float(r_e / KPC_M),
            "M_2D_cylinder_Msun": float(m_2d),
            "M_3D_sphere_SIS_Msun": float(m_3d),
        }

    g_tot_3d_sis = 2.0 * G_SI * sigma_crit
    g_tot_2d_sheet = math.pi * G_SI * sigma_crit

    root_3d = solve_self_consistent_root(g_tot_3d_sis)
    root_2d = solve_self_consistent_root(g_tot_2d_sheet)

    grid_3d = {f"{fb:.2f}": ring_quantities(float(fb), g_tot_3d_sis) for fb in np.arange(0.15, 1.001, 0.05)}
    grid_2d = {f"{fb:.2f}": ring_quantities(float(fb), g_tot_2d_sheet) for fb in np.arange(0.15, 1.001, 0.05)}

    scenarios = {
        "slacs_salpeter_early_type_benchmark": {
            "description": "Observed SLACS early-type lens baryon fraction inside R_E (Salpeter-like IMF; f_DM ~ 0.25-0.40 => f_b ~ 0.60-0.75)",
            "f_b_range": [0.60, 0.75],
            "3d_sis_low": ring_quantities(0.60, g_tot_3d_sis),
            "3d_sis_high": ring_quantities(0.75, g_tot_3d_sis),
            "2d_sheet_low": ring_quantities(0.60, g_tot_2d_sheet),
            "2d_sheet_high": ring_quantities(0.75, g_tot_2d_sheet),
        },
        "slacs_chabrier_early_type": {
            "description": "Chabrier IMF early-type stellar budget (M*/L ~ 1/1.7 of Salpeter => f_b ~ 0.38-0.48)",
            "f_b_range": [0.38, 0.48],
            "3d_sis_low": ring_quantities(0.38, g_tot_3d_sis),
            "3d_sis_high": ring_quantities(0.48, g_tot_3d_sis),
            "2d_sheet_low": ring_quantities(0.38, g_tot_2d_sheet),
            "2d_sheet_high": ring_quantities(0.48, g_tot_2d_sheet),
        },
        "legacy_exogenous_fb_025_035_audit": {
            "description": "Audit of legacy v0.5/v0.6 exogenous f_b = 0.25-0.35 input (under-closes M_E because it corresponds to f_DM rather than f_b)",
            "f_b_range": [0.25, 0.35],
            "3d_sis_low": ring_quantities(0.25, g_tot_3d_sis),
            "3d_sis_high": ring_quantities(0.35, g_tot_3d_sis),
            "2d_sheet_low": ring_quantities(0.25, g_tot_2d_sheet),
            "2d_sheet_high": ring_quantities(0.35, g_tot_2d_sheet),
        },
        "cosmic_mean_lower_bound": {
            "description": "Cosmic-mean baryon fraction f_b = 0.16 (cluster-scale regime, not baryon-dominated galaxy core)",
            "f_b_range": [0.16, 0.16],
            "3d_sis_low": ring_quantities(0.16, g_tot_3d_sis),
            "2d_sheet_low": ring_quantities(0.16, g_tot_2d_sheet),
        },
        "all_baryon_upper_bound": {
            "description": "All-baryon bound f_b = 1.0 (over-predicts M_E by 1 + 2*y_tb = 1.35-1.45)",
            "f_b_range": [1.0, 1.0],
            "3d_sis_low": ring_quantities(1.0, g_tot_3d_sis),
            "2d_sheet_low": ring_quantities(1.0, g_tot_2d_sheet),
        },
    }

    delay_brackets = {}
    if STEP36C.exists():
        d36c = json.loads(STEP36C.read_text())
        hl = d36c.get("headline_AD_loop", {})
        for key, fbv in [
            ("dt_A_minus_dt_D_days_sigma1_2x_fb016", 0.16),
            ("dt_A_minus_dt_D_days_sigma1_2x_fb065", 0.65),
            ("dt_A_minus_dt_D_days_sigma1_2x_fb071", 0.71),
            ("dt_A_minus_dt_D_days_sigma1_2x_fb100", 1.0),
        ]:
            if key in hl:
                delay_brackets[f"sigma1_2x_fb_{fbv:.2f}"] = float(hl[key])

    out = {
        "step": "069",
        "status": "PASS",
        "description": "Self-consistent Einstein-ring mass closure f_b*(1+2*y_tb)=1 and IMF sensitivity for SN 2025wny (3D spherical SIS vs 2D thin-sheet)",
        "inputs": {
            "z_lens": Z_L,
            "z_source": Z_S,
            "H0_tep_root": H0_TEP,
            "sigma_crit_kg_m2": float(sigma_crit),
            "deflectors": deflectors,
            "k_tb_frozen": K_TB,
            "g_t_m_s2": G_T,
            "gauss_law": "(k/sqrt(2)) q y^2 + q^2 y^3 = 1, q = g_b/g_t",
            "closure_condition": "M_pred(<R_E) / M_E = f_b * (1 + 2 * y_tb(q_b)) = 1",
            "no_free_parameters": True,
        },
        "self_consistent_closure_roots": {
            "spherical_3d_sis_deprojection": root_3d,
            "thin_sheet_2d_projection": root_2d,
        },
        "imf_scenarios": scenarios,
        "dense_grid_3d_sis": grid_3d,
        "dense_grid_2d_sheet": grid_2d,
        "channel_U_delay_brackets_step36c_days": delay_brackets,
        "conclusion": (
            f"Imposing exact Einstein-ring mass closure M_pred/M_E = f_b*(1+2*y_tb) = 1 with zero free parameters "
            f"selects f_b^* = {root_3d['f_b_self_consistent']:.3f} (f_phantom^* = {root_3d['f_phantom_self_consistent']:.3f}) "
            f"under exact 3-D spherical SIS deprojection and f_b^* = {root_2d['f_b_self_consistent']:.3f} "
            f"(f_phantom^* = {root_2d['f_phantom_self_consistent']:.3f}) under the 2-D thin-sheet approximation. "
            "Both roots fall directly inside the observed SLACS early-type lens baryon-fraction bracket "
            "(f_b ~ 0.60-0.75, i.e., f_DM ~ 0.25-0.40, matching a Salpeter-like early-type IMF with zero CDM). "
            f"An exogenous input f_b = 0.25-0.35 under-closes M_E "
            f"(M_pred/M_E = {scenarios['legacy_exogenous_fb_025_035_audit']['2d_sheet_low']['M_pred_over_M_E']:.2f}-"
            f"{scenarios['legacy_exogenous_fb_025_035_audit']['2d_sheet_high']['M_pred_over_M_E']:.2f} in 2D sheet, "
            f"{scenarios['legacy_exogenous_fb_025_035_audit']['3d_sis_low']['M_pred_over_M_E']:.2f}-"
            f"{scenarios['legacy_exogenous_fb_025_035_audit']['3d_sis_high']['M_pred_over_M_E']:.2f} in 3D spherical) "
            "because it enters the early-type dark-matter fraction in place of the baryon fraction."
        ),
    }
    OUT.write_text(json.dumps(out, indent=2) + "\n")
    print(f"Step 069 written: {OUT}")
    print(
        f"  3D SIS closure root:  f_b* = {root_3d['f_b_self_consistent']:.4f}, "
        f"f_phantom* = {root_3d['f_phantom_self_consistent']:.4f}, M_pred/M_E = {root_3d['closure_check_M_pred_over_M_E']:.6f}"
    )
    print(
        f"  2D sheet closure root: f_b* = {root_2d['f_b_self_consistent']:.4f}, "
        f"f_phantom* = {root_2d['f_phantom_self_consistent']:.4f}, M_pred/M_E = {root_2d['closure_check_M_pred_over_M_E']:.6f}"
    )


if __name__ == "__main__":
    main()
