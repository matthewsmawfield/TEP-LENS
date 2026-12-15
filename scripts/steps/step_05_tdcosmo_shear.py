#!/usr/bin/env python3
"""
TEP-LENS: Step 05 - TDCOSMO Quad-Lens Temporal Shear Test

For quad-lens quasar systems, four images provide three independent pairwise
delays. Under GR, these form a set of geometrically consistent delays tied
to a single underlying potential. Under the log-magnification proxy model,
the differential temporal shear between image pairs of different magnification
introduces a systematic offset in the delay ratios relative to the GR lens
model prediction.

This is a predicted-sensitivity screen: it asks whether the predicted TEP
proxy shift exceeds the published delay measurement uncertainty. It is NOT
an observed detection of TEP in these systems.

Input data are loaded from data/tdcosmo_delay_provenance.json, a curated
provenance table recording per-row publication, measured pair orientation,
reference image, and validation status (see issues.md #67). Corrections
relative to the pre-audit hard-coded table:
    - DES0408-5354: rows are AB -112.1+/-2.1, AD -155.5+/-12.8, BD -42.4+/-17.6
      (Courbin et al. 2018); the spurious -128.4+/-5.1 row was DES0407-5006
      cross-contamination and has been removed.
    - RXJ1131-1231 and B1608+656: delays are referenced to image B
      (Suyu et al. 2013; Fassnacht et al. 2002 / Suyu et al. 2006), so the
      informative pairs are correctly labelled D-B.
    - PG1115+080: excluded from the proxy tally because Bonvin et al. 2018
      delays are blended-A (A1+A2) while the flux proxies are resolved
      per-image; provenance magnitudes are retained for downstream use.
    - SN Encore: reported as a separate supernova comparison row, not
      mixed into the quasar-pair denominator.
"""

import json
import sys
from pathlib import Path
import numpy as np

PROJECT_ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(PROJECT_ROOT))
from scripts.utils.logger import print_status
from scripts.utils.tep_config import KAPPA_LENS, SIGMA_KAPPA_LENS

STEP_NUM = "05"
PROVENANCE_PATH = PROJECT_ROOT / "data" / "tdcosmo_delay_provenance.json"

def safe_json_default(obj):
    if hasattr(obj, 'item'):
        return obj.item()
    raise TypeError(f"Object of type {type(obj)} is not JSON serializable")

def propagate_error(*errs):
    return float(np.sqrt(sum(e**2 for e in errs)))

# ------------------------------------------------------------------
# Load the curated provenance table. Every row names its measured pair
# explicitly ("X-Y" = t_X - t_Y), so no reference-image string parsing
# is needed and pair orientation cannot be silently mislabelled.
# ------------------------------------------------------------------
def load_provenance():
    with open(PROVENANCE_PATH) as f:
        return json.load(f)["systems"]

def parse_pair(pair):
    """'X-Y' -> (X, Y). Images may be multi-character (1a, 1b, A1, A2)."""
    first, second = pair.split("-")
    return first, second

def tep_fractional_shift(flux_i, flux_j, alpha=KAPPA_LENS):
    """
    Signed fractional TEP proxy shift for pair (i, j):
        delta_frac = alpha * log10(mu_i / mu_j)
    with flux ratios as the magnification proxy. Positive means image i
    traverses a relatively deeper potential than image j and arrives
    relatively later.
    """
    if flux_i <= 0 or flux_j <= 0:
        return 0.0
    return alpha * np.log10(flux_i / flux_j)


def pair_shift(fluxes, pair, dt_days, alpha=KAPPA_LENS):
    """
    Signed predicted TEP proxy shift for a measured pair.
    Under the proxy model dt_obs = dt_geom * (Gamma_i / Gamma_j), so
        delta_t = dt * alpha * log10(mu_i / mu_j)
    using the SIGNED observed delay as the estimate of the signed
    geometric delay. Reversing the pair reverses both dt and the log
    flux ratio, leaving the signed shift exactly invariant (verified
    by regression test): both directions then say "the measured delay
    is delta_t longer than the GR geometric prediction".
    """
    first, second = parse_pair(pair)
    flux_i = fluxes[first]
    flux_j = fluxes[second]
    delta_frac = tep_fractional_shift(flux_i, flux_j, alpha)
    return float(delta_frac * dt_days), float(delta_frac), float(
        np.log10(flux_i / flux_j)
    )


def exceeds_delay_measurement_noise(pair):
    return 0 < pair["dt_err_days"] < abs(pair["tep_predicted_shift_days"])


def tally_count(system_results, kappa, flux_noise_frac=0.0, rng=None,
                include_supernova=False):
    """Count rows whose |predicted shift| exceeds the published delay error."""
    count = 0
    for sysname, sdata in system_results.items():
        meta = sdata["metadata"]
        if meta.get("type") == "supernova" and not include_supernova:
            continue
        fluxes = dict(meta["flux_ratios"])
        if flux_noise_frac > 0.0 and rng is not None:
            fluxes = {
                img: f * max(rng.normal(1.0, flux_noise_frac), 1e-3)
                for img, f in fluxes.items()
            }
        for pr in sdata["pair_results"]:
            dt = pr["dt_obs_days"]
            shift, _, _ = pair_shift(fluxes, pr["pair"], dt, alpha=kappa)
            if 0 < pr["dt_err_days"] < abs(shift):
                count += 1
    return count


def monte_carlo_tally(system_results, n_realizations=20000, seed=20261209):
    """
    Uncertainty distribution of the detectability tally under (a) 10% and
    30% independent fractional flux-ratio noise at the nominal coupling,
    and (b) joint 10% flux noise plus the kappa_lens 1-sigma envelope.
    The exact integer tally is proxy-fragile; report the distribution.
    """
    rng = np.random.default_rng(seed)
    results = {}

    for label, noise in (("flux_noise_10pct", 0.10), ("flux_noise_30pct", 0.30)):
        counts = np.array([
            tally_count(system_results, KAPPA_LENS, noise, rng)
            for _ in range(n_realizations)
        ])
        results[label] = {
            "median_count": float(np.median(counts)),
            "p_count_exactly_2": float(np.mean(counts == 2)),
            "p_count_ge_3": float(np.mean(counts >= 3)),
            "count_histogram": {str(k): int(v) for k, v in
                                zip(*np.unique(counts, return_counts=True))},
        }

    # Joint: 10% flux noise + coupling drawn from N(kappa, sigma_kappa)
    kappa_draws = rng.normal(KAPPA_LENS, SIGMA_KAPPA_LENS, n_realizations)
    counts_joint = np.array([
        tally_count(system_results, kappa_draws[i], 0.10, rng)
        for i in range(n_realizations)
    ])
    results["joint_kappa_envelope"] = {
        "kappa_draws": "N(KAPPA_LENS, SIGMA_KAPPA_LENS)",
        "median_count": float(np.median(counts_joint)),
        "p_count_exactly_2": float(np.mean(counts_joint == 2)),
        "p_count_ge_3": float(np.mean(counts_joint >= 3)),
        "p_count_ge_1": float(np.mean(counts_joint >= 1)),
    }

    # Per-survivor pass probabilities under 10% flux noise at nominal kappa
    survivors = {}
    for sysname in ("RXJ1131-1231", "B1608+656"):
        sdata = system_results[sysname]
        for pr in sdata["pair_results"]:
            if pr["passes_noise_ceiling"]:
                key = f"{sysname} {pr['pair']}"
                fluxes = sdata["metadata"]["flux_ratios"]
                passes = 0
                for _ in range(n_realizations):
                    noisy = {
                        img: f * max(rng.normal(1.0, 0.10), 1e-3)
                        for img, f in fluxes.items()
                    }
                    shift, _, _ = pair_shift(noisy, pr["pair"],
                                             pr["dt_obs_days"])
                    if abs(shift) > pr["dt_err_days"]:
                        passes += 1
                survivors[key] = float(passes / n_realizations)
    results["survivor_pass_probability_10pct"] = survivors
    return results


def main():
    print_status(f"STEP {STEP_NUM}: TDCOSMO Quad-Lens Temporal Shear Test", "TITLE")

    kappa_tep = KAPPA_LENS
    print_status(f"TEP coupling alpha = {kappa_tep} (empirical lensing-sector coupling)")

    out_dir = PROJECT_ROOT / "results" / "outputs"
    out_dir.mkdir(parents=True, exist_ok=True)
    fig_dir = PROJECT_ROOT / "results" / "figures"
    fig_dir.mkdir(parents=True, exist_ok=True)

    tdcosmo_systems = load_provenance()

    system_results = {}
    all_log_flux_ratios = []
    all_tep_residuals = []

    for sysname, sdata in tdcosmo_systems.items():
        print_status(f"Processing {sysname}...")
        delays = sdata.get("delays", [])
        fluxes = sdata.get("flux_ratios", {})
        excluded = bool(sdata.get("proxy_exclusion"))

        pair_results = []
        if not excluded:
            for row in delays:
                pair = row["pair"]
                dt = row["value_days"]
                # Conservative symmetric sigma: the larger asymmetric side.
                dt_err = max(row["err_plus_days"], row["err_minus_days"])

                shift, delta_frac, log_fr = pair_shift(fluxes, pair, dt,
                                                       alpha=kappa_tep)
                passes = 0 < dt_err < abs(shift)

                pair_results.append({
                    "pair": pair,
                    "dt_obs_days": dt,
                    "dt_err_days": dt_err,
                    "dt_err_plus_days": row["err_plus_days"],
                    "dt_err_minus_days": row["err_minus_days"],
                    "log10_flux_ratio": log_fr,
                    "tep_fractional_residual": delta_frac,
                    "tep_predicted_shift_days": shift,
                    "proxy_propagated_err_days": float(dt_err * abs(delta_frac)),
                    "passes_noise_ceiling": bool(passes),
                    "publication": row["publication"],
                })

                print_status(
                    f"  {sysname} {pair}: dt={dt:+.1f}±{dt_err}d, "
                    f"log(F_i/F_j)={log_fr:+.3f}, "
                    f"TEP_shift={shift:+.3f}d, pass={passes}"
                )

                all_log_flux_ratios.append(log_fr)
                all_tep_residuals.append(shift)

        system_results[sysname] = {
            "metadata": {k: v for k, v in sdata.items()
                         if k not in ("delays",)},
            "pair_results": pair_results,
        }

    # ------------------------------------------------------------------
    # Tally: quasar rows only; SN Encore reported separately.
    # ------------------------------------------------------------------
    quasar_pairs = [
        pr for sysname, sdata in system_results.items()
        if sdata["metadata"].get("type") == "quasar"
        for pr in sdata["pair_results"]
    ]
    sn_pairs = [
        pr for sysname, sdata in system_results.items()
        if sdata["metadata"].get("type") == "supernova"
        for pr in sdata["pair_results"]
    ]
    n_detectable_quasar = sum(p["passes_noise_ceiling"] for p in quasar_pairs)
    n_quasar_total = len(quasar_pairs)
    n_detectable_sn = sum(p["passes_noise_ceiling"] for p in sn_pairs)

    survivor_names = [
        f"{sysname} {pr['pair']}"
        for sysname, sdata in system_results.items()
        if sdata["metadata"].get("type") == "quasar"
        for pr in sdata["pair_results"]
        if pr["passes_noise_ceiling"]
    ]

    print_status(
        f"Quasar pairs with |TEP_shift| > 1sigma_meas: "
        f"{n_detectable_quasar}/{n_quasar_total} "
        f"({', '.join(survivor_names)})"
    )
    print_status(
        f"Supernova comparison rows passing: {n_detectable_sn}/{len(sn_pairs)}"
    )

    # ------------------------------------------------------------------
    # Statistical summary: Spearman rank correlation between
    # log(flux ratio) and signed TEP predicted shift. Tautological by
    # construction (the shift is computed from the flux ratio and delay);
    # reported for completeness only.
    # ------------------------------------------------------------------
    from scipy.stats import spearmanr
    log_fr = np.array(all_log_flux_ratios)
    tep_r = np.array(all_tep_residuals)
    rho, pval = spearmanr(log_fr, tep_r)

    print_status(f"Spearman rho(log_flux_ratio, signed TEP_shift) = {rho:.3f}, p = {pval:.4f}")
    print_status("The shifts are computed from the flux ratios and delays, so this correlation is not independent evidence.")
    print_status("The physically meaningful test is the magnitude of predicted shifts vs measurement errors.")

    # ------------------------------------------------------------------
    # Monte Carlo uncertainty of the tally
    # ------------------------------------------------------------------
    mc = monte_carlo_tally(system_results)
    print_status(
        f"MC tally (10% flux noise): median={mc['flux_noise_10pct']['median_count']:.0f}, "
        f"P(count=2)={mc['flux_noise_10pct']['p_count_exactly_2']:.3f}, "
        f"P(count>=3)={mc['flux_noise_10pct']['p_count_ge_3']:.3f}"
    )
    print_status(
        f"MC tally (joint kappa envelope): median={mc['joint_kappa_envelope']['median_count']:.0f}, "
        f"P(count>=1)={mc['joint_kappa_envelope']['p_count_ge_1']:.3f}"
    )

    # ------------------------------------------------------------------
    # Figure: TEP predicted shift vs log flux ratio, per system.
    # Error bars are the PUBLISHED delay measurement uncertainties
    # (the quantity the tally actually tests against), not the tiny
    # proxy-propagated prediction errors whose use caused the original
    # 16/18 overclaim (issues.md #67).
    # ------------------------------------------------------------------
    try:
        import matplotlib
        matplotlib.use('Agg')
        import matplotlib.pyplot as plt
        from scripts.utils.plot_style import set_pub_style, COLORS

        set_pub_style()
        fig, ax = plt.subplots(figsize=(9, 5))

        colors_sys = {
            "HE0435-1223": COLORS["accent"],
            "WFI2033-4723": "#2196F3",
            "DES0408-5354": "#4CAF50",
            "RXJ1131-1231": "#9C27B0",
            "PG1115+080": "#FF9800",
            "B1608+656": "#795548",
            "J1206+4332": "#607D8B",
            "SN Encore": COLORS["highlight"],
        }
        markers_sys = {
            "HE0435-1223": "o",
            "WFI2033-4723": "s",
            "DES0408-5354": "^",
            "RXJ1131-1231": "v",
            "PG1115+080": "<",
            "B1608+656": ">",
            "J1206+4332": "D",
            "SN Encore": "*",
        }

        for sysname, sdata in system_results.items():
            if not sdata["pair_results"]:
                continue
            xs, ys, yerrs = [], [], []
            for pr in sdata["pair_results"]:
                xs.append(pr["log10_flux_ratio"])
                ys.append(pr["tep_predicted_shift_days"])
                yerrs.append(pr["dt_err_days"])
            ax.errorbar(
                xs, ys, yerr=yerrs,
                fmt=markers_sys[sysname], color=colors_sys[sysname],
                markersize=8, capsize=4, linewidth=1.5,
                label=sysname, zorder=4
            )

        ax.axhline(0, color="black", linewidth=0.8, linestyle="--", zorder=2)
        ax.axvline(0, color="black", linewidth=0.4, linestyle=":", zorder=2)
        ax.set_xlabel(r"$\log_{10}(F_i / F_j)$  [relative magnification proxy]",
                      )
        ax.set_ylabel(r"TEP predicted delay shift $\delta t_{\rm TEP}$ [days]",
                      )
        ax.set_title(
            rf"TDCOSMO Quad-Lens Temporal Shear ($\alpha={kappa_tep}$)"
            + "\n(error bars: published delay measurement uncertainty)",
            pad=10
        )
        ax.legend(loc="upper left")
        # fig.tight_layout()

        out_fig = fig_dir / f"step_{STEP_NUM}_tdcosmo_shear.png"
        fig.savefig(out_fig)
        plt.close(fig)
        print_status(f"Figure saved to {out_fig}")

    except ImportError:
        print_status("matplotlib not available, skipping figure.", "WARNING")

    results = {
        "step": STEP_NUM,
        "status": "success",
        "kappa_tep": kappa_tep,
        "provenance_file": str(PROVENANCE_PATH.relative_to(PROJECT_ROOT)),
        "systems": system_results,
        "summary": {
            "n_systems": len(system_results),
            "n_quasar_pairs_total": n_quasar_total,
            "n_detectable_quasar_pairs": n_detectable_quasar,
            "detectable_quasar_pairs": survivor_names,
            "n_sn_comparison_rows": len(sn_pairs),
            "n_detectable_sn_rows": n_detectable_sn,
            "n_pairs_total_all_rows": len(all_tep_residuals),
            "spearman_rho": float(rho),
            "spearman_pval": float(pval),
            "test_type": "predicted_sensitivity_check",
            "monte_carlo_tally": mc,
            "interpretation": (
                "Light-curve measurement-noise sensitivity ceiling for the "
                "operational log-magnification proxy at kappa_lens=-0.055. "
                "These are PREDICTED shifts, NOT observed detections of TEP. "
                "Only the long-baseline, high-contrast D-B pairs of RXJ1131-1231 "
                "and B1608+656 sit above the published delay noise; galaxy-scale "
                "quasar pairs are otherwise sub-noise at current light-curve "
                "precision. The tally is proxy-fragile (see monte_carlo_tally) "
                "and is NOT a measurement of the canonical TEP environmental "
                "transfer function, which requires per-image potential/"
                "convergence reconstruction (Step 055). The Spearman correlation "
                "is tautological by construction because the shift is computed "
                "from the flux ratio and delay."
            ),
            "caveat": (
                "These systems do not permit a full geometric blind-prediction residual test "
                "because the independent pairwise delays close by construction. The analysis here "
                "is a structural sensitivity check: it asks whether the predicted TEP proxy shift "
                "pattern exceeds measurement noise, not whether TEP is detected."
            ),
        },
    }

    output_path = out_dir / f"step_{STEP_NUM}_tdcosmo_shear.json"
    with open(output_path, "w") as f:
        json.dump(results, f, indent=2, default=safe_json_default)

    print_status(f"Results saved to {output_path}")
    print_status(f"Step {STEP_NUM} complete.")

if __name__ == "__main__":
    main()
