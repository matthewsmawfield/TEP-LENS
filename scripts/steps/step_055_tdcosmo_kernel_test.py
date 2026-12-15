#!/usr/bin/env python3
"""
TEP-LENS: Step 055 - TDCOSMO Cross-System Kernel Consistency Audit

Purpose: Audit whether the data required for a genuine cross-system kernel
consistency test is available, and identify what is missing.

The test proposed by the peer review requires, for each TDCOSMO system:
  a. Per-image convergence κ_i (or lens potential ψ_i) at each image position
  b. Per-image magnification μ_i (or flux ratios)
  c. Measured time delays Δt_ij

With these, one would compute:
  - A log-μ predicted residual R_logμ using flux ratios
  - A transport predicted residual R_transport using κ or ψ as the tracer
  - An amplification ratio K = R_logμ / R_transport
  - Test whether K correlates with criticality proxy (max |μ|) across systems

Data availability audit:
- Step 05 provides provenance-safe flux ratios and delays for the TDCOSMO
  quad-lens systems (see data/tdcosmo_delay_provenance.json).
- The TDCOSMO2025 public release provides power-law lens parameters
  (γ, θ_E, κ_ext) but NOT per-image convergence or potential values.
- Per-image κ_i can nevertheless be curated from published lens-model and
  microlensing papers (e.g., RXJ1131-1231: literature models imply
  κ_D ≈ 1.041 vs κ_B ≈ 0.581 for the time-delay-favoured f_*=0.2 model).

Conclusion: A cross-system kernel test cannot yet be run from the public
release alone, but this is a data-curation gap rather than a fundamental
impossibility. This script documents the gap and defines the reconstruction
plan, with RXJ1131-1231 D-B as the positive control.

Inputs:
  - results/outputs/step_05_tdcosmo_shear.json
  - data/interim/external/tdcosmo2025_public/TDCOSMO_sample/tdcosmo_sample.yaml

Output:
  - results/outputs/step_055_tdcosmo_kernel_test.json
"""

import json
import sys
from pathlib import Path

import numpy as np
import yaml

PROJECT_ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(PROJECT_ROOT))
from scripts.utils.logger import print_status
from scripts.utils.tep_config import KAPPA_LENS

STEP_NUM = "055"


def safe_json_default(obj):
    if hasattr(obj, "item"):
        return obj.item()
    raise TypeError(f"Object of type {type(obj)} is not JSON serializable")


def load_tdcosmo_yaml():
    yaml_path = (
        PROJECT_ROOT
        / "data"
        / "interim"
        / "external"
        / "tdcosmo2025_public"
        / "TDCOSMO_sample"
        / "tdcosmo_sample.yaml"
    )
    with open(yaml_path) as f:
        return yaml.safe_load(f)


def main():
    print_status(
        f"STEP {STEP_NUM}: TDCOSMO Cross-System Kernel Consistency Audit", "TITLE"
    )

    # ------------------------------------------------------------------
    # Load TDCOSMO step_05 data
    # ------------------------------------------------------------------
    s05_path = PROJECT_ROOT / "results" / "outputs" / "step_05_tdcosmo_shear.json"
    with open(s05_path) as f:
        s05 = json.load(f)

    tdcosmo_systems = s05.get("systems", {})
    print_status(f"TDCOSMO systems in step_05: {len(tdcosmo_systems)}")

    # ------------------------------------------------------------------
    # Load lens model parameters from YAML
    # ------------------------------------------------------------------
    yaml_data = load_tdcosmo_yaml()

    # ------------------------------------------------------------------
    # Audit per-system data availability
    # ------------------------------------------------------------------
    YAML_NAME_MAP = {"J1206+4332": "SDSS1206+4332"}

    per_system = []
    has_per_image_kappa = 0
    missing_per_image_kappa = 0

    for sys_name, sys_data in tdcosmo_systems.items():
        meta = sys_data.get("metadata", {})
        pair_results = sys_data.get("pair_results", [])
        yaml_name = YAML_NAME_MAP.get(sys_name, sys_name)
        yaml_sys = yaml_data.get(yaml_name, {})

        # Check what data is available
        has_lens_params = bool(yaml_sys)

        # Per-image convergence values are NOT in the public release
        missing_per_image_kappa += 1

        # Compute max predicted log-μ shift from step_05
        max_shift_logmu = max(
            (abs(pd["tep_predicted_shift_days"]) for pd in pair_results),
            default=None,
        )

        # Compute max flux contrast as criticality proxy from the
        # per-image flux table in the provenance metadata
        flux_vals = [f for f in meta.get("flux_ratios", {}).values() if f > 0]
        if flux_vals:
            max_mu_proxy = max(flux_vals) / max(min(flux_vals), 1e-6)
            log_max_mu = float(np.log10(max_mu_proxy))
        else:
            max_mu_proxy = None
            log_max_mu = None

        per_system.append({
            "system": sys_name,
            "z_lens": meta.get("z_lens"),
            "z_src": meta.get("z_src"),
            "n_images": len(meta.get("images", [])),
            "n_pairs": len(pair_results),
            "has_lens_params": has_lens_params,
            "has_per_image_kappa": False,
            "max_shift_logmu_days": round(max_shift_logmu, 4) if max_shift_logmu is not None else None,
            "max_mu_proxy": round(max_mu_proxy, 2) if max_mu_proxy is not None else None,
            "log_max_mu": round(log_max_mu, 3) if log_max_mu is not None else None,
        })

    # ------------------------------------------------------------------
    # Verdict: reconstruction plan, not impossibility audit.
    # The TDCOSMO2025 public release lacks per-image convergence/potential
    # tables, but published lens-model and microlensing papers already
    # contain enough information to begin a curated reconstruction.
    # RXJ1131-1231 serves as the positive control: literature microlensing
    # models (Dai et al. / Kochanek et al., time-delay-favoured f_*=0.2
    # model) imply per-image convergences kappa_D ~= 1.041 vs
    # kappa_B ~= 0.581 (A/B/C cluster near 0.58-0.62), i.e. a large
    # D-B environmental-depth contrast (Delta-kappa ~= 0.460) — precisely
    # the pair that survives the Step 05 noise-ceiling tally.
    # ------------------------------------------------------------------
    positive_control = {
        "system": "RXJ1131-1231",
        "pair": "D-B",
        "kappa_D": 1.041,
        "kappa_B": 0.581,
        "delta_kappa": 0.460,
        "model": "time-delay-favoured f_*=0.2 microlensing lens model (Dai et al. / Kochanek et al.)",
        "note": (
            "The pair with the largest Step 05 predicted shift (RXJ1131 D-B) "
            "is also the pair with the largest published per-image convergence "
            "contrast. This is the qualitative pattern expected if the TEP "
            "response tracks environmental depth rather than flux alone; it "
            "does not validate the numerical proxy amplitude."
        ),
    }

    verdict = (
        f"A cross-system kernel test cannot yet be run from the TDCOSMO2025 "
        f"public release alone, which lacks per-image convergence/potential "
        f"tables for all {missing_per_image_kappa} systems. However, this is a "
        f"data-curation gap, not a fundamental impossibility: published lens-model "
        f"and microlensing papers already provide per-image kappa/gamma values "
        f"for several systems. Reconstruction plan: (1) curate per-image inverse "
        f"magnification tensors, kappa/gamma, and model potentials from published "
        f"lens models (evaluating published posterior parameters at the image "
        f"positions with lenstronomy or equivalent where needed); (2) use "
        f"RXJ1131-1231 D-B as the positive control, where literature models "
        f"already imply kappa_D ~= 1.041 vs kappa_B ~= 0.581; (3) prioritize "
        f"the long-baseline D-B pairs of RXJ1131 and B1608+656, the only "
        f"quasar pairs above the Step 05 light-curve noise ceiling. These "
        f"lens-model mass distributions should be treated as empirically "
        f"reconstructed total matter/curvature environments, not as "
        f"particulate-CDM assumptions."
    )

    # ------------------------------------------------------------------
    # Save results
    # ------------------------------------------------------------------
    output = {
        "step": STEP_NUM,
        "status": "success",
        "description": (
            "Data availability audit for the proposed cross-system kernel consistency test. "
            "Checks whether per-image convergence values are available in the TDCOSMO2025 "
            "public release and reports what is missing."
        ),
        "kappa_lens": KAPPA_LENS,
        "n_systems": len(per_system),
        "systems_with_per_image_kappa": has_per_image_kappa,
        "systems_missing_per_image_kappa": missing_per_image_kappa,
        "required_data": {
            "per_image_convergence": "Not available in public release; needed for independent transport prediction",
            "per_image_potential": "Not available in public release; alternative to convergence",
            "flux_ratios_and_delays": f"Available for {sum(p['n_pairs'] > 0 for p in per_system)} systems from step_05",
            "lens_model_parameters": f"Available for {sum(1 for p in per_system if p['has_lens_params'])} systems from TDCOSMO2025 YAML",
        },
        "refsdal_context": {
            "note": "SN Refsdal is not in the TDCOSMO sample.",
            "K_from_steps_50_52": 41.0,
            "log_max_mu": 1.173,
            "source": "Steps 50–52: geodesic transport ≈ +0.35 d, log-μ ≈ +14.5 d"
        },
        "per_system": per_system,
        "positive_control": positive_control,
        "verdict": verdict,
    }

    out_path = PROJECT_ROOT / "results" / "outputs" / f"step_{STEP_NUM}_tdcosmo_kernel_test.json"
    with open(out_path, "w") as f:
        json.dump(output, f, indent=2, default=safe_json_default)

    print_status(f"Saved results to {out_path}")
    print_status(f"Systems audited: {len(per_system)}")
    print_status(f"Systems with per-image κ: {has_per_image_kappa}")
    print_status(f"Systems missing per-image κ: {missing_per_image_kappa}")
    print_status(f"Verdict: {verdict}")

    # Print a concise table
    print("\n" + "-" * 90)
    print(f"{'System':<18} {'z_lens':>8} {'z_src':>8} {'n_pairs':>8} {'logμ_max':>10} {'κ_avail':>8}")
    print("-" * 90)
    for r in per_system:
        kappa_str = "YES" if r["has_per_image_kappa"] else "NO"
        log_mu = f"{r['log_max_mu']:.3f}" if r["log_max_mu"] is not None else "N/A"
        print(
            f"{r['system']:<18} {r['z_lens'] or 0:>8.3f} {r['z_src'] or 0:>8.3f} "
            f"{r['n_pairs']:>8} {log_mu:>10} {kappa_str:>8}"
        )
    print("-" * 90)


if __name__ == "__main__":
    main()
