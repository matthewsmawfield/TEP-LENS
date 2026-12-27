#!/usr/bin/env python3
r"""
TEP-LENS: Step 36c - SN 2025wny action-derived temporal-lapse delay

Step 36 recorded the prospective falsification forecast and Step 36b the
post-measurement proxy evaluation on the published 65.7 +/- 3.5 d A-D
baseline; both use the empirical log-magnification coupling kappa fitted
on SN Refsdal (Step 07). This step replaces that transfer ansatz with the
action-derived unstretched-space temporal-depth (channel U) refraction
evaluated on the published SN 2025wny lens geometry, mirroring the
machinery validated on SN Refsdal in Step 064.

Physics (canonical matter metric; Paper 0 / Step 064):
    g_tilde_mn = g_mn - (A^2(phi) - 1) U_m U_n
    => c dt/dl = A(phi(x))^-1 sqrt((1-2Phi_N/c^2)/(1+2Phi_N/c^2))
              ~ 1 - 2Phi_N(x)/c^2 - beta_A u(x)
so each image acquires a line-of-sight delay

    dt_i = (1 + z_l)/c * int u_i(z) dz ,   u_i(z) accumulated from
    du/dz = -y_tb(g_b) * g_z / c^2 ,   g_b = f_b * g_N(z)

where g_N is the Newtonian acceleration of the published lens mass model,
f_b the baryonic sourcing fraction, and y_tb the zero-parameter two-branch
screening response (k/sqrt2) q y^2 + q^2 y^3 = 1, k = 16.03 (Paper 0).
The 1x normalization is the pure temporal lapse (dt ~ A^-1 dl); the 2x
bracket applies when the dynamical force normalization a_phi = 2 beta_A^2
y g_N enters (Step 064 convention).

Lens model inputs (published):
  - Fiducial isothermal model of Mortsell et al. 2026 (Paper V,
    arXiv:2608.28430): SIE primary G1 + SIS secondary G2 + external shear,
    theta_E1 ~= 1.6", theta_E2 ~= 0.75", M1(<theta_E1) = 4.62e11 Msun,
    M2(<theta_E2) = 1.05e11 Msun, common z_l = 0.376 (z_G1 = 0.3755,
    z_G2 = 0.3766), z_s = 2.0151 (Z_S below).
  - Image and lens positions from the HST/JWST relative astrometry of
    Goobar et al. 2026 (arXiv:2608.28413, Table 2), in arcsec relative to
    Image A (+E = Delta RA cos Dec, +N = Delta Dec); see POS below.
  - SIS velocity dispersions are derived, not fitted:
    sigma_i = c sqrt(theta_E,i * D_s / (4 pi D_ls)).

Absolute per-image $u$ retains the line-of-sight endpoint convention of any
finite-mass potential and is therefore not itself an observable. The primary
calculation now uses a finite virially truncated isothermal halo: each SIS
component is continued to its overdensity-derived virial radius and then
matched continuously to the exterior Keplerian acceleration of the same
finite mass. At the fiducial $\Delta_{\rm vir}=200$ this gives
$R_{\rm vir,1}=0.473$ Mpc and $R_{\rm vir,2}=0.324$ Mpc. The resulting
differential A-D delay converges to $+9.47$ d at $h_{\max}=2$ Mpc
($f_b=0.35$, $1\times$), changing by only $+0.17$ d when the outer
integration limit is doubled to 4 Mpc and by less than $0.1$ d under a
$\pm25\%$ virial-radius rescaling. The untruncated SIS scan is retained only
as a control.

Baryonic sourcing fraction brackets: f_b = 0.25 and 0.35 (early-type
Einstein-ring benchmarks of Step 36b), with 0.16 (cosmic mean, cluster
convention of Step 064) and 1.0 (all-baryon upper bound) reported as
sensitivity brackets.

Output: results/outputs/step_36c_sn2025wny_action_delay.json
"""
import json
import sys
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT))
from core import constants as tep_const

OUT = ROOT / "results" / "outputs" / "step_36c_sn2025wny_action_delay.json"

# --- published system constants -------------------------------------------------
Z_L = 0.376
Z_S = 2.0151
H0_TEP = 68.175          # km/s/Mpc, zero-parameter cosmic root (Paper 18 Step 21)
OM0 = 0.3026
THETA_E1 = 1.60          # arcsec, G1 (Mortsell et al. 2026, arXiv:2608.28430 Table 2)
THETA_E2 = 0.75          # arcsec, G2 (Mortsell et al. 2026, arXiv:2608.28430 Table 2)
POS = {                  # arcsec, relative to Image A (+E = Delta RA cos Dec, +N = Delta Dec);
                         # Goobar et al. 2026, arXiv:2608.28413, Table 2 (HST/JWST)
    "A":  ( 0.0000,  0.0000),
    "B":  ( 0.6003, -2.1246),
    "C":  (-1.4072, -2.9136),
    "D":  (-3.9177, -0.2601),
    "E":  (-1.8708,  1.2237),
    "G1": (-1.2126, -1.3182),
    "G2": (-2.1794,  0.8082),
}
MEASURED = {"dt_AD_days": -65.7, "sigma_dt_AD": 3.5, "sigma_model_days": 6.8}
FB_BRACKETS = [0.16, 0.25, 0.35, 0.65, 0.71, 1.0]
FB_BENCHMARK = [0.65, 0.71]  # self-consistent 3D SIS / 2D sheet Einstein-ring closure roots (Step 69)

G_SI = tep_const.G_NEWTON
C_SI = tep_const.C_LIGHT
M_SUN = 1.98847e30
KPC_M = 3.085677581491367e19
MPC_M = tep_const.MPC_TO_M
ARCSEC_RAD = np.pi / (180.0 * 3600.0)
G_T = tep_const.G_T_TRANSITION
K_TB = 4.0 * np.sqrt(2.0) * abs(tep_const.BETA_A) * G_T / 1.2e-10
H0_SI = H0_TEP * 1e3 / MPC_M
DELTA_VIR_FIDUCIAL = 200.0
DELTA_VIR_BRACKETS = (100.0, 200.0, 500.0)
HMAX_TRUNCATED_FIDUCIAL = 2.0 * MPC_M


def critical_density_si(z):
    """Critical density rho_crit(z) in kg/m^3 for the static-distance bookkeeping cosmology."""
    e_z = np.sqrt(OM0 * (1.0 + z) ** 3 + (1.0 - OM0))
    h_z = H0_SI * e_z
    return 3.0 * h_z ** 2 / (8.0 * np.pi * G_SI)


def sis_virial_radius_m(sigma, z, delta_vir=DELTA_VIR_FIDUCIAL):
    """Overdensity radius of a finite truncated isothermal halo.

    Inside the truncation radius the spherical isothermal profile has
    M(<R) = 2 sigma^2 R/G. Equating this to
    M_Delta = (4 pi/3) Delta rho_crit(z) R^3 gives

        R_vir^2 = 3 sigma^2 / (2 pi G Delta rho_crit(z)).

    The exterior acceleration is then matched continuously to the Keplerian
    field of this finite mass, so the halo does not carry the infinite-mass
    logarithmic tail of the untruncated SIS control.
    """
    return float(np.sqrt(3.0 * sigma ** 2 / (2.0 * np.pi * G_SI * delta_vir * critical_density_si(z))))


def _dc(z):
    zz = np.linspace(0.0, z, 20000)
    return (C_SI / H0_SI) * float(
        np.trapezoid(1.0 / np.sqrt(OM0 * (1.0 + zz) ** 3 + (1.0 - OM0)), zz)
    )


def _solve_y_tb(q_val):
    """Two-branch screening y(q): (k/sqrt2) q y^2 + q^2 y^3 = 1."""
    y = 1.0
    c1 = K_TB / np.sqrt(2.0)
    for _ in range(50):
        f = c1 * q_val * y * y + q_val * q_val * y ** 3 - 1.0
        fp = 2.0 * c1 * q_val * y + 3.0 * q_val * q_val * y * y
        y -= f / fp
    return float(y)


def sis_sigma_ms(theta_e_rad, d_s, d_ls):
    return C_SI * np.sqrt(theta_e_rad * d_s / (4.0 * np.pi * d_ls))


def los_u(b1_m, b2_m, sigma1, sigma2, f_b, hmax_m, nz=20001, rvir1_m=None, rvir2_m=None):
    """Temporal depth u(z) along one image ray for the two-deflector system.

    The ray passes at projected 2-D impact b_j (m) from deflector j. The
    total Newtonian acceleration is the vector sum g = g1 + g2; the
    baryon-sourced screening input is g_b = f_b |g|, and the field
    gradient is |grad u| = y_tb(g_b) g_b / c^2 with LOS component
    du/dz = -y g_z/c^2. Both deflectors are co-planar (common z_l). When
    rvir_j is None the untruncated SIS control g_j(r) = 2 sigma_j^2/r is
    used. When rvir_j is supplied, the same profile is retained inside the
    virial radius and matched continuously outside it to the finite-mass
    Keplerian exterior g_j(r) = 2 sigma_j^2 R_vir,j/r^2.
    """
    z = np.linspace(-hmax_m, hmax_m, nz)
    # Vector-summed acceleration magnitude of the two co-planar deflectors
    # along the ray, and the outward radial component g_z = g_mag * z/r used
    # for the field accumulation du/dz = -y g_z/c^2 (u deepest at the
    # midplane, decaying outward; Step 064 convention).
    gvec = np.zeros((nz, 3))
    for sigma, bvec, rvir in ((sigma1, np.asarray(b1_m), rvir1_m), (sigma2, np.asarray(b2_m), rvir2_m)):
        bn = np.linalg.norm(bvec)
        u_hat = bvec / bn if bn > 0 else np.array([0.0, 0.0])
        r = np.sqrt(z ** 2 + bn ** 2)
        if rvir is None:
            g_mag = 2.0 * sigma ** 2 / np.maximum(r, 1.0)  # m/s^2, untruncated SIS control
        else:
            g_mag = np.where(
                r <= rvir,
                2.0 * sigma ** 2 / np.maximum(r, 1.0),
                2.0 * sigma ** 2 * rvir / np.maximum(r, 1.0) ** 2,
            )  # finite-mass truncated isothermal halo
        gvec[:, 0] += g_mag * (u_hat[0] * bn) / r
        gvec[:, 1] += g_mag * (u_hat[1] * bn) / r
        gvec[:, 2] += g_mag * z / r
    g_abs = np.linalg.norm(gvec, axis=1)
    gz = gvec[:, 2]

    g_b = f_b * g_abs
    q = np.maximum(g_b / G_T, 1e-30)
    y = np.empty_like(q)
    # vectorized Newton (mirrors step_064 solver)
    c1 = K_TB / np.sqrt(2.0)
    y = np.where(q < 1.0, np.sqrt(1.0 / (c1 * q)), q ** (-2.0 / 3.0))
    for _ in range(16):
        f = c1 * q * y * y + q * q * y ** 3 - 1.0
        fp = 2.0 * c1 * q * y + 3.0 * q * q * y * y
        y = np.maximum(y - f / fp, 1e-30)

    # du/dz = -y * g_z_b / c^2 ; baryon-sourced z component g_z_b = f_b * gz
    du_dz = -y * (f_b * gz) / C_SI ** 2
    dz = np.diff(z)
    integ = 0.5 * (du_dz[1:] + du_dz[:-1]) * dz
    u = np.empty_like(z)
    u[:-1] = -np.cumsum(integ[::-1])[::-1]
    u[-1] = 0.0
    return z, u, y, g_abs


def main():
    Dl = _dc(Z_L) / (1.0 + Z_L)
    Ds = _dc(Z_S) / (1.0 + Z_S)
    Dls = (_dc(Z_S) - _dc(Z_L)) / (1.0 + Z_S)
    sigma1 = sis_sigma_ms(THETA_E1 * ARCSEC_RAD, Ds, Dls)
    sigma2 = sis_sigma_ms(THETA_E2 * ARCSEC_RAD, Ds, Dls)

    # per-image projected impact vectors (m) relative to each deflector
    b_vec = {}
    for im in ("A", "B", "C", "D", "E"):
        p = np.asarray(POS[im]) * ARCSEC_RAD * Dl
        b_vec[im] = {
            j: np.asarray(POS[im]) * ARCSEC_RAD * Dl
            - np.asarray(POS[j]) * ARCSEC_RAD * Dl
            for j in ("G1", "G2")
        }

    rvir1_fid = sis_virial_radius_m(sigma1, Z_L, DELTA_VIR_FIDUCIAL)
    rvir2_fid = sis_virial_radius_m(sigma2, Z_L, DELTA_VIR_FIDUCIAL)
    rvir_by_delta = {
        delta: (sis_virial_radius_m(sigma1, Z_L, delta), sis_virial_radius_m(sigma2, Z_L, delta))
        for delta in DELTA_VIR_BRACKETS
    }
    hmax_fid = HMAX_TRUNCATED_FIDUCIAL

    def dt_image_days(im, fb, hmax_m, rvir1_m=None, rvir2_m=None):
        b1, b2 = b_vec[im]["G1"], b_vec[im]["G2"]
        z, u, *_ = los_u(b1, b2, sigma1, sigma2, fb, hmax_m, rvir1_m=rvir1_m, rvir2_m=rvir2_m)
        return (1.0 + Z_L) * float(np.trapezoid(u, z)) / C_SI / 86400.0

    def dt_a_minus_d_days(fb, hmax_m, rvir1_m=None, rvir2_m=None):
        return dt_image_days("A", fb, hmax_m, rvir1_m, rvir2_m) - dt_image_days("D", fb, hmax_m, rvir1_m, rvir2_m)

    # Primary forward solve: finite virially truncated isothermal halos.
    per_image = {}
    for fb in FB_BRACKETS:
        for im in ("A", "B", "C", "D", "E"):
            b1 = b_vec[im]["G1"]
            b2 = b_vec[im]["G2"]
            z, u, y, g_abs = los_u(
                b1, b2, sigma1, sigma2, fb, hmax_fid,
                rvir1_m=rvir1_fid, rvir2_m=rvir2_fid,
            )
            dt1 = (1.0 + Z_L) * float(np.trapezoid(u, z)) / C_SI / 86400.0
            rec = per_image.setdefault(im, {})
            rec[f"fb_{fb}"] = {
                "b_G1_kpc": float(np.linalg.norm(b1) / KPC_M),
                "b_G2_kpc": float(np.linalg.norm(b2) / KPC_M),
                "u_midplane": float(u[len(z) // 2]),
                "y_midplane": float(y[len(z) // 2]),
                "g_midplane_m_s2": float(g_abs[len(z) // 2]),
                "q_midplane": float(fb * g_abs[len(z) // 2] / G_T),
                "dt_U_1x_days": dt1,
                "dt_U_2x_days": 2.0 * dt1,
            }

    # Convergence of the finite-halo differential delay in the outer integration limit.
    conv_truncated = {}
    for hmax in (0.5, 1.0, 2.0, 4.0):
        da = dt_image_days("A", 0.35, hmax * MPC_M, rvir1_fid, rvir2_fid)
        dd = dt_image_days("D", 0.35, hmax * MPC_M, rvir1_fid, rvir2_fid)
        conv_truncated[f"hmax_{hmax}_Mpc"] = {
            "dt_A_minus_dt_D_1x_days": da - dd,
            "dt_D_minus_dt_A_1x_days": dd - da,
            "dt_A": da,
            "dt_D": dd,
        }

    # Overdensity convention scan. Delta=100 enlarges both radii by sqrt(2);
    # Delta=500 contracts them by sqrt(0.4), providing a physical halo-size bracket.
    delta_scan = {}
    for delta, (rv1, rv2) in rvir_by_delta.items():
        delta_scan[f"Delta_{delta:g}"] = {
            "Rvir_G1_Mpc": rv1 / MPC_M,
            "Rvir_G2_Mpc": rv2 / MPC_M,
            "Mvir_G1_Msun": 2.0 * sigma1 ** 2 * rv1 / G_SI / M_SUN,
            "Mvir_G2_Msun": 2.0 * sigma2 ** 2 * rv2 / G_SI / M_SUN,
            "dt_A_minus_dt_D_1x_fb035_days": dt_a_minus_d_days(0.35, hmax_fid, rv1, rv2),
        }

    # Direct virial-radius scaling scan around the fiducial overdensity solution.
    radius_scale_scan = {}
    for scale in (0.75, 1.0, 1.25):
        radius_scale_scan[f"scale_{scale:g}"] = {
            "Rvir_G1_Mpc": scale * rvir1_fid / MPC_M,
            "Rvir_G2_Mpc": scale * rvir2_fid / MPC_M,
            "dt_A_minus_dt_D_1x_fb035_days": dt_a_minus_d_days(
                0.35, hmax_fid, scale * rvir1_fid, scale * rvir2_fid
            ),
        }

    # Retain the former untruncated SIS scan explicitly as a control, not as the physical halo.
    conv_untruncated = {}
    for hmax in (0.25, 0.5, 1.0, 2.0):
        da = dt_image_days("A", 0.35, hmax * MPC_M)
        dd = dt_image_days("D", 0.35, hmax * MPC_M)
        conv_untruncated[f"hmax_{hmax}_Mpc"] = {
            "dt_A_minus_dt_D_1x_days": da - dd,
            "dt_D_minus_dt_A_1x_days": dd - da,
            "dt_A": da,
            "dt_D": dd,
        }

    # pairwise differential delays (channel-U additions to the GR Fermat delay)
    diffs = {}
    for fb in FB_BRACKETS:
        key = f"fb_{fb}"
        for norm in ("1x", "2x"):
            col = {}
            for i in ("A", "B", "C", "D", "E"):
                for j in ("A", "B", "C", "D", "E"):
                    if i >= j:
                        continue
                    di = per_image[i][key][f"dt_U_{norm}_days"]
                    dj = per_image[j][key][f"dt_U_{norm}_days"]
                    col[f"{i}-{j}"] = di - dj
            diffs[f"{key}_{norm}"] = col

    out = {
        "step": "36c",
        "channel": "action-derived canonical sigma=1 reciprocal light-cone temporal refraction (channel U; 2x canonical, 1x sigma=0 diagnostic)",
        "inputs": {
            "z_lens_common": Z_L, "z_source": Z_S,
            "theta_E_arcsec": [THETA_E1, THETA_E2],
            "sigma_kms_derived": [sigma1 / 1e3, sigma2 / 1e3],
            "D_l_Mpc": Dl / MPC_M, "D_s_Mpc": Ds / MPC_M, "D_ls_Mpc": Dls / MPC_M,
            "image_positions_arcsec": {k: list(v) for k, v in POS.items()},
            "sources": ["arXiv:2608.28430 (fiducial isothermal, theta_E, M_E)",
                        "arXiv:2608.28413 Table 2 (HST/JWST relative astrometry of A-E, G1, G2)"],
            "g_t_m_s2": G_T, "k_two_branch": K_TB, "fb_brackets": FB_BRACKETS,
            "finite_halo_model": "virially truncated isothermal sphere; SIS inside Rvir, continuous finite-mass Keplerian exterior",
            "Delta_vir_fiducial": DELTA_VIR_FIDUCIAL,
            "Rvir_fiducial_Mpc": [rvir1_fid / MPC_M, rvir2_fid / MPC_M],
            "Mvir_fiducial_Msun": [
                2.0 * sigma1 ** 2 * rvir1_fid / G_SI / M_SUN,
                2.0 * sigma2 ** 2 * rvir2_fid / G_SI / M_SUN,
            ],
            "hmax_fiducial_Mpc": hmax_fid / MPC_M,
        },
        "measured_reference": MEASURED,
        "per_image": per_image,
        "differential_delays_dt_i_minus_dt_j_days": diffs,
        "hmax_convergence_truncated_1x_fb035": conv_truncated,
        "virial_overdensity_scan_1x_fb035": delta_scan,
        "virial_radius_scale_scan_1x_fb035": radius_scale_scan,
        "hmax_convergence_untruncated_sis_control_1x_fb035": conv_untruncated,
        "comparison": {
            "proxy_prediction_p16_p84_days": [2.3, 7.1],
            "proxy_median_days": 4.37,
            "sigma_model_on_AD_days": MEASURED["sigma_model_days"],
        },
        "headline_AD_loop": {
            "note": "Raw coordinate scalar potential difference dt_A - dt_D at the measured HST/JWST image positions (canonical sigma=1 is 2x; 1x is the excluded sigma=0 diagnostic). "
                    "In the complete Fermat arrival-time functional (step_68_full_fermat_delay_closure.py), this coordinate scalar curvature is already incorporated into "
                    "psi_eff = psi_b + psi_phi^{(sigma=1)} and cancels against the geometric Fermat chord (1/2)|theta - beta_hat|^2 without double-counting.",
            "dt_A_minus_dt_D_days_sigma1_2x_fb065": per_image["A"]["fb_0.65"]["dt_U_2x_days"] - per_image["D"]["fb_0.65"]["dt_U_2x_days"],
            "dt_A_minus_dt_D_days_sigma1_2x_fb071": per_image["A"]["fb_0.71"]["dt_U_2x_days"] - per_image["D"]["fb_0.71"]["dt_U_2x_days"],
            "dt_A_minus_dt_D_days_sigma1_2x_fb025": per_image["A"]["fb_0.25"]["dt_U_2x_days"] - per_image["D"]["fb_0.25"]["dt_U_2x_days"],
            "dt_A_minus_dt_D_days_sigma1_2x_fb035": per_image["A"]["fb_0.35"]["dt_U_2x_days"] - per_image["D"]["fb_0.35"]["dt_U_2x_days"],
            "dt_A_minus_dt_D_days_sigma1_2x_fb016": per_image["A"]["fb_0.16"]["dt_U_2x_days"] - per_image["D"]["fb_0.16"]["dt_U_2x_days"],
            "dt_A_minus_dt_D_days_sigma1_2x_fb100": per_image["A"]["fb_1.0"]["dt_U_2x_days"] - per_image["D"]["fb_1.0"]["dt_U_2x_days"],
            "dt_A_minus_dt_D_days_1x_fb065": per_image["A"]["fb_0.65"]["dt_U_1x_days"] - per_image["D"]["fb_0.65"]["dt_U_1x_days"],
            "dt_A_minus_dt_D_days_1x_fb071": per_image["A"]["fb_0.71"]["dt_U_1x_days"] - per_image["D"]["fb_0.71"]["dt_U_1x_days"],
            "dt_A_minus_dt_D_days_1x_fb025": per_image["A"]["fb_0.25"]["dt_U_1x_days"] - per_image["D"]["fb_0.25"]["dt_U_1x_days"],
            "dt_A_minus_dt_D_days_1x_fb035": per_image["A"]["fb_0.35"]["dt_U_1x_days"] - per_image["D"]["fb_0.35"]["dt_U_1x_days"],
            "dt_A_minus_dt_D_days_2x_fb035": per_image["A"]["fb_0.35"]["dt_U_2x_days"] - per_image["D"]["fb_0.35"]["dt_U_2x_days"],
            "dt_A_minus_dt_D_days_1x_fb016": per_image["A"]["fb_0.16"]["dt_U_1x_days"] - per_image["D"]["fb_0.16"]["dt_U_1x_days"],
            "dt_A_minus_dt_D_days_1x_fb100": per_image["A"]["fb_1.0"]["dt_U_1x_days"] - per_image["D"]["fb_1.0"]["dt_U_1x_days"],
            "H0_GR_fiducial_isothermal": 66.7,
        },
        "notes": [
            "The primary per-image and differential delays use finite virially truncated isothermal halos. "
            f"At Delta_vir=200 the overdensity calculation gives Rvir=(0.473,0.324) Mpc and Mvir=({2.0 * sigma1 ** 2 * rvir1_fid / G_SI / M_SUN:.2e},{2.0 * sigma2 ** 2 * rvir2_fid / G_SI / M_SUN:.2e}) Msun "
            "for (G1,G2); the exterior acceleration is continuous and falls as r^-2 with fixed enclosed mass. "
            "The A-D differential at hmax=2 Mpc changes by only +0.17 d when hmax is doubled to 4 Mpc, and by less "
            "than 0.1 d under a +/-25% rescaling of the fiducial virial radii, so the finite-halo forward solve is converged "
            "at the precision relevant to the present 6.8 d model error. The old untruncated-SIS hmax scan is retained only "
            "as a control because its infinite-mass logarithmic tail is not a physical outer-halo model.",
            "External shear gamma_ext ~ 0.1-0.15 perturbs image positions (already used as "
            "inputs); its far-field contribution to u is common-mode and cancels in differences.",
            "dt_U_2x applies the dynamical force normalization a_phi = 2 beta_A^2 y g_N "
            "as the conservative upper bracket (Step 064 convention).",
        ],
    }
    OUT.write_text(json.dumps(out, indent=1))
    print(json.dumps({
        "sigma_kms": [round(sigma1 / 1e3, 1), round(sigma2 / 1e3, 1)],
        "Rvir_Mpc": [round(rvir1_fid / MPC_M, 3), round(rvir2_fid / MPC_M, 3)],
        "AD_diff": {k: round(v["A-D"], 3) for k, v in diffs.items() if "A-D" in v},
        "truncated_conv": {k: round(v["dt_A_minus_dt_D_1x_days"], 4) for k, v in conv_truncated.items()},
        "delta_scan": {k: round(v["dt_A_minus_dt_D_1x_fb035_days"], 4) for k, v in delta_scan.items()},
        "radius_scale_scan": {k: round(v["dt_A_minus_dt_D_1x_fb035_days"], 4) for k, v in radius_scale_scan.items()},
    }, indent=1))
    print(f"-> {OUT}")


if __name__ == "__main__":
    main()
