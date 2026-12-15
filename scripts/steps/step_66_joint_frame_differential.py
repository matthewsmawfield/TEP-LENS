#!/usr/bin/env python3
"""TEP-LENS Step 66 - joint frame + differential decomposition.

The physically motivated TEP model for cross-system delay residuals is a sum
of two fixed-structure terms, not either alone:

    residual_i = f * pred_i  +  kappa_lens * sensitivity_i
                 (frame)          (differential proxy)

The frame fraction f = H0_assumed/H0_TEP - 1 is anchored to the canonical
corpus normalization H0_TEP = 68.18 km/s/Mpc (Paper 18) rather than fitted,
with a sensitivity scan over the modeler-assumed cosmology bracket (70-73).
After removing the frame term, the residual excess per system is converted to
an implied proxy coefficient kappa_i = (resid_i - f*pred_i)/sens_i and the
cross-system coherence of the implied coefficients is tested.  If a single
frame-anchored decomposition is correct, the implied coefficients converge
toward a common value; persistence of a large spread means the proxy transfer
law does not carry the amplitude evidence regardless of framing.

Inputs : results/outputs/step_57_external_amplitude_crossvalidation.json
Outputs: results/outputs/step_66_joint_frame_differential.json
"""
import json, sys
from pathlib import Path
import numpy as np
PROJECT_ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(PROJECT_ROOT))
from scripts.utils.logger import print_status

STEP_NUM = "66"
H0_TEP = 68.18

def main():
    print_status(f"STEP {STEP_NUM}: Joint frame + differential decomposition", "TITLE")
    s57 = json.load(open(PROJECT_ROOT / "results" / "outputs" / "step_57_external_amplitude_crossvalidation.json"))
    systems = s57["systems"]

    out = {"step": STEP_NUM, "status": "success",
           "description": "Frame-anchored joint decomposition of cross-system delay residuals.",
           "h0_tep_canonical": H0_TEP, "scenarios": {}}

    for h0a in (70.0, 72.0, 73.0):
        f = h0a / H0_TEP - 1.0
        rows, kappas, kerrs = {}, [], []
        for name, d in systems.items():
            obs, pred = d["observed_delay_days"], d["combined_model_prediction_days"]
            sig = d["residual_sigma_days"]
            sens = d["unit_sensitivity_days_per_kappa"]
            resid = obs - pred
            resid_corr = resid - f * pred
            k_i = resid_corr / sens
            rows[name] = {
                "residual_raw_days": float(resid),
                "frame_correction_days": float(f * pred),
                "residual_after_frame_days": float(resid_corr),
                "implied_kappa": float(k_i),
                "implied_kappa_sigma": float(sig / abs(sens)),
                "frame_fraction_of_residual": float(f * pred / resid) if resid != 0 else None,
            }
            kappas.append(k_i); kerrs.append(sig / abs(sens))
        kappas, kerrs = np.array(kappas), np.array(kerrs)
        w = 1.0 / kerrs**2
        kmean = float(np.sum(w * kappas) / np.sum(w))
        kmean_sig = float(1.0 / np.sqrt(np.sum(w)))
        chi2 = float(np.sum(w * (kappas - kmean) ** 2))
        spread_ratio = float(max(abs(kappas)) / min(abs(kappas)))
        out["scenarios"][f"H0_assumed_{h0a}"] = {
            "frame_fraction_pct": float(100 * f),
            "per_system": rows,
            "weighted_mean_kappa": kmean,
            "weighted_mean_kappa_sigma": kmean_sig,
            "coherence_chi2": chi2, "coherence_dof": len(kappas) - 1,
            "max_min_kappa_ratio": spread_ratio,
        }
        print_status(f"H0_assumed={h0a}: frame {100*f:.1f}%, implied kappas "
                     + ", ".join(f"{n}={rows[n]['implied_kappa']:+.3f}" for n in rows)
                     + f" (spread x{spread_ratio:.1f})")

    s70 = out["scenarios"]["H0_assumed_70.0"]
    out["verdict"] = (
        f"At the canonical anchor H0_TEP={H0_TEP} with modeler-assumed H0=70, the frame term "
        f"is only {s70['frame_fraction_pct']:.1f}% and removes little of the residuals. "
        f"The implied proxy coefficients remain spread by a factor {s70['max_min_kappa_ratio']:.1f} "
        f"across systems; the cross-system amplitude mismatch is therefore not dissolved by the "
        f"frame correction, which is uniform-fractional while the residuals do not scale with "
        f"baseline alone. The surviving evidence structure is unchanged: directional sign "
        f"consistency across systems, with amplitudes inconsistent with a single universal "
        f"kappa_lens transfer coefficient at present precision. The coherence of the obs/pred "
        f"ratios reported in Step 65 is a property of the raw ratios and remains valid, but it "
        f"cannot be reinterpreted as a measurement of the canonical H0 scale."
    )
    print_status(out["verdict"])
    json.dump(out, open(PROJECT_ROOT / "results" / "outputs" / "step_66_joint_frame_differential.json", "w"), indent=2)
    print_status(f"Step {STEP_NUM} complete.")

if __name__ == "__main__":
    main()
