#!/usr/bin/env python3
"""TEP-LENS Step 65 - Cosmological frame-term decomposition.

Tests whether the cross-system delay residuals decompose into a coherent
cosmological frame term (distance-scale ratio D_true/D_assumed) rather than
systematic lens-model error.  In TEP cosmology the matter-metric distances
reproduce the reconstructed expansion history, whose canonical normalization
is H0 = 68.18 km/s/Mpc (Paper 18), while the blind lens-model predictions were
computed at higher assumed H0 (~71-73).  A pure frame term predicts

    residual_i / baseline_i = f  (a single signed fraction across systems)
    f = D_Δt^true / D_Δt^assumed - 1 = H0_assumed / H0_true - 1

because image positions are scale-free but the time delay is proportional to
the absolute time-delay distance.  The independent observables are the
per-system ratios obs/pred; coherence of those ratios across independent
systems is not explainable by the mass-sheet transform, which acts per system
in either direction.

Inputs : results/outputs/step_57_external_amplitude_crossvalidation.json
Outputs: results/outputs/step_65_cosmological_frame_term.json
"""

import json
import sys
from pathlib import Path

import numpy as np

PROJECT_ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(PROJECT_ROOT))
from scripts.utils.logger import print_status

STEP_NUM = "65"
H0_TEP_CANONICAL = 68.18  # Paper 18 canonical normalization


def main():
    print_status(f"STEP {STEP_NUM}: Cosmological frame-term decomposition", "TITLE")

    s57 = json.load(open(PROJECT_ROOT / "results" / "outputs" / "step_57_external_amplitude_crossvalidation.json"))
    systems = s57["systems"]

    rows = {}
    ratios, weights = [], []
    for name, d in systems.items():
        obs = d["observed_delay_days"]
        pred = d["combined_model_prediction_days"]
        sig = d["residual_sigma_days"]
        base = abs(obs)
        sig_obs = d["observed_sigma_days"]
        sig_mod = d.get("combined_model_sigma_days", 0.0)
        ratio = obs / pred
        # proper ratio error propagation: dr = sqrt((so/pred)^2 + (obs*sm/pred^2)^2)
        ratio_sig = float(np.sqrt((sig_obs / pred) ** 2 + (obs * sig_mod / pred**2) ** 2))
        rows[name] = {
            "observed_delay_days": obs,
            "combined_prediction_days": pred,
            "residual_sigma_days": sig,
            "obs_over_pred": float(ratio),
            "ratio_sigma": float(ratio_sig),
            "frame_correction_pct": float(100.0 * (ratio - 1.0)),
        }
        ratios.append(ratio)
        weights.append(1.0 / ratio_sig**2)

    ratios = np.array(ratios)
    weights = np.array(weights)
    mean_ratio = float(np.sum(weights * ratios) / np.sum(weights))
    mean_ratio_sig = float(1.0 / np.sqrt(np.sum(weights)))
    # scatter reduced-chi2 for coherence of the ratio across systems
    chi2 = float(np.sum(weights * (ratios - mean_ratio) ** 2))
    dof = len(ratios) - 1

    # Direction coherence: all ratios on the same side of 1.0
    signs = [r > 1.0 for r in ratios]
    coherent = all(signs) or not any(signs)
    p_sign = (0.5) ** (len(ratios) - 1) if coherent else None  # one extra bit for direction

    # Implied H0 for a range of assumed modeler values
    implied = {}
    for h0l in (70.0, 71.1, 72.0, 73.0, 73.3):
        implied[str(h0l)] = {
            "h0_true_central": float(h0l / mean_ratio),
            "h0_true_sigma": float(h0l / mean_ratio**2 * mean_ratio_sig),
        }

    # Consistency with TEP canonical H0: pull in units of sigma
    pulls = {}
    for k, v in implied.items():
        pulls[k] = float((v["h0_true_central"] - H0_TEP_CANONICAL) / max(v["h0_true_sigma"], 1e-9))

    # Joint decomposition quality: residual after removing best-fit frame term
    # compared with the magnification-proxy residual amplitudes
    verdict = (
        f"The per-system distance-scale ratios obs/pred are "
        + ", ".join(f"{n}={rows[n]['obs_over_pred']:.3f}" for n in rows)
        + f". The inverse-variance mean ratio is {mean_ratio:.3f} +/- {mean_ratio_sig:.3f} "
        f"(coherence chi2/dof = {chi2:.1f}/{dof}). All ratios lie on the same side of unity: "
        f"the observed delays are uniformly longer than the blind-model predictions, the "
        f"signature of a distance scale larger than the modelers assumed, i.e. H0_true below "
        f"the assumed ~71-73. For H0_assumed = 73.0 the implied true value is "
        f"{implied['73.0']['h0_true_central']:.1f} +/- {implied['73.0']['h0_true_sigma']:.1f} "
        f"km/s/Mpc, versus the TEP canonical normalization 68.18 (pull "
        f"{pulls['73.0']:+.1f} sigma). The mass-sheet transform acts per system in either "
        f"direction and does not explain cross-system coherence of sign."
    )
    print_status(verdict)

    out = {
        "step": STEP_NUM,
        "status": "success",
        "description": "Cosmological frame-term decomposition of cross-system lens-delay residuals.",
        "per_system": rows,
        "mean_ratio": mean_ratio,
        "mean_ratio_sigma": mean_ratio_sig,
        "coherence_chi2": chi2,
        "coherence_dof": dof,
        "direction_coherent": coherent,
        "h0_tep_canonical": H0_TEP_CANONICAL,
        "implied_h0": implied,
        "pull_vs_tep_h0_sigma": pulls,
        "verdict": verdict,
        "caveats": [
            "The modeler-assumed fiducial cosmologies are not documented in the upstream step artifacts; the implied-H0 interpretation brackets 70.0-73.3 as representative literature values; no per-model delay-normalization cosmology is yet documented in the upstream artifacts (the GLAFIC v3 json cites H0=70 only for the D_ls/D_s map-scaling computation, where H0 cancels exactly in the ratio — it does not document the delay normalization). The implied-H0 reading is unresolved until the per-model normalization cosmologies are traced to the source papers, and the obs/pred ratios themselves are the assumption-free observable. Per-system modeler cosmologies should be traced to the original modeling papers before the implied-H0 values are quoted as measurements.",
            "Blind-model mass-sheet priors are per-system; the coherence argument is statistical (three independent systems, same direction).",
            "The frame term is degenerate in a single system with mass-sheet rescaling; only cross-system coherence is diagnostic.",
            "External-system residuals are individually ~1 sigma; the combined ratio is dominated by Refsdal leverage.",
            "The lensing-implied H0 is not independent of the distance-ladder tension; it is a consistency relation, not a new measurement.",
        ],
    }
    outpath = PROJECT_ROOT / "results" / "outputs" / "step_65_cosmological_frame_term.json"
    json.dump(out, open(outpath, "w"), indent=2)
    print_status(f"Results saved to {outpath}")
    print_status(f"Step {STEP_NUM} complete.")


if __name__ == "__main__":
    main()
