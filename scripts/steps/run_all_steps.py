#!/usr/bin/env python3
"""
TEP-LENS: Run All Analysis Steps

This script runs the complete reproducible analysis pipeline for the 
TEP Lensing Time Delay Closure Test.

Usage:
    python scripts/steps/run_all_steps.py
"""

import json
import subprocess
import sys
from pathlib import Path

PROJECT_ROOT = Path(__file__).resolve().parents[2]
STEPS_DIR = PROJECT_ROOT / "scripts" / "steps"
sys.path.insert(0, str(PROJECT_ROOT))
from scripts.utils.logger import print_status

STEPS = [
    "step_00_fetch_literature_and_cross_paper_data.py",  # arXiv + TEP cross-paper coefficients
    "step_01_fetch_snh0pe_data.py",   # Compile SN Refsdal + H0pe + 2025wny catalog
    "step_02_gr_closure.py",            # GR null test: all 5 loops = 0
    "step_03_tep_closure.py",           # TEP closure residuals: best loop SNR=78
    "step_04_plot_closure.py",          # Figures: loop comparison + baseline scaling
    "step_05_tdcosmo_shear.py",         # TDCOSMO quad-lens temporal shear test
    "step_06_kappa_sensitivity.py",     # Kappa scan: SNR is coupling-independent (geometric)
    "step_07_observed_vs_predicted.py", # Evidence: observed vs blind model predictions
    "step_08_new_evidence.py",          # Extended evidence: delay-mu corr, coupling inference, H0pe sensitivity
    "step_09_precision_roadmap.py",     # TEP precision roadmap simulation
    "step_10_h0_tension.py",            # H0 internal-consistency check, not tension resolution
    "step_11_model_dependence.py",      # Model dependence robustness (N_eff, LOO, exact sign-flip)
    "step_12_microlensing_robustness.py", # Microlensing nuisance Monte Carlo robustness
    "step_13_bayes_model_comparison.py", # Bayesian GR vs TEP comparison with hierarchical nuisance
    "step_14_external_chain_ingestion.py", # Public H0LiCOW/TDCOSMO chain ingestion and coverage summary
    "step_15_external_informed_inflation.py", # External-chain-informed uncertainty inflation stress test
    "step_16_independence_tier_significance.py", # Tiered significance synthesis (independence-aware)
    "step_17_directional_odds.py", # Directional Bayes-factor expansion for sign-based evidence
    "step_18_external_dataset_registry.py", # External-dataset shortlist + local ingestion-readiness for TEP-LENS
    "step_19_tdcosmo2025_ingestion.py", # Standalone TDCOSMO2025 public ingestion (local-first, API fallback)
    "step_30_cosmograil_temporal_shear.py",       # COSMOGRAIL temporal shear analysis
    "step_31_cosmograil_validation.py",           # COSMOGRAIL validation
    "step_32_kappa_proxy_validation.py",          # Kappa proxy validation with elliptical+shear comparison
    "step_03_tep_closure.py",                     # Refresh Step 03 closure JSON to embed updated Step 32 proxy_validation
    "step_32b_temporal_shear_figure.py",          # COSMOGRAIL temporal-shear diagnostic figures
    "step_33_einstein_cross_null.py",             # Einstein-cross null test (single-lever fragility)
    "step_34_agnostic_rank_test.py",              # Ansatz-free rank test
    "step_35_single_contrast_dominance.py",       # Signal-energy concentration and effective degrees of freedom
    "step_36_falsification_forward_prediction.py", # Forward-prediction falsification thresholds for SN 2025wny
    "step_36b_sn2025wny_measured_baseline_update.py", # Post-measurement proxy evaluation on the measured 65.7 d A-D baseline
    "step_36c_sn2025wny_action_delay.py",         # Action-derived channel-U delay on published two-deflector lens geometry
    "step_37_multi_system_evidence.py",           # Multi-system evidence accumulation projection
    "step_38_cosmograil_cross_system.py",         # COSMOGRAIL cross-system directional consistency diagnostic
    "step_38_sn_encore_residuals.py",             # SN Encore blind-prediction residual test
    "step_39_sn_h0pe_residuals.py",             # SN H0pe blind-prediction residual test
    "step_40_cross_system_trio.py",             # Cross-system trio evidence synthesis
    "step_41_null_channel_discriminator.py",    # TEP-vs-generic-bias discriminator (amplitude vs sign)
    "step_42_precision_persistence.py",         # Does the SX residual vanish as lens-model precision improves?
    "step_43_kappa_precision_forecast.py",      # Forecast: convergence precision needed to de-systematize the mu->kappa amplitude
    "step_44_direct_kappa_residual.py",         # Loop residual using GLAFIC v3 model kappa (Kelly+2023) vs flux proxy — sign test
    "step_45_proxy_robustness_sweep.py",        # Systematic proxy-tracer robustness across all available lens models
    "step_46_tdcosmo_kappa_tracer_robustness.py", # Cross-system proxy-robustness using TDCOSMO sample
    "step_50_psi_transport.py",                   # Lensing-potential transport integration (psi-tracer) — endpoint clock-ratio diagnostic
    "step_51_geodesic_transport.py",              # 3D potential-path diagnostic; static conformal term cancels against GR
    "step_56_transport_lapse.py",                 # Conformal-cancellation audit for the thin-lens psi path integral
    "step_57_external_amplitude_crossvalidation.py", # Refsdal hold-out amplitude test with shared-observation covariance
    "step_052_transfer_kernel_bridge.py",         # Response-transfer audit: canonical tracer comparison table
    "step_053_amplification_kernel.py",           # Descriptive scale-ratio diagnostic; not a physical amplification derivation
    "step_054_transfer_kernel_first_principles.py", # Phenomenological Jacobian transfer-kernel ansatz diagnostic
    "step_055_tdcosmo_kernel_test.py",            # Cross-system kernel consistency audit: TDCOSMO sample data availability
    "step_58_h0_channel_audit.py",                # H0LiCOW/TDCOSMO-class time-delay channel audit under the TEP mechanism (issue 11-9)
    "step_65_cosmological_frame_term.py",           # Cosmological frame-term decomposition of cross-system delay residuals
    "step_66_joint_frame_differential.py",        # Frame-anchored joint decomposition of cross-system delay residuals
    "step_67_within_system_ratio.py",             # Frame-free within-system delay-ratio test for SN H0pe
    "step_60_mass_slip_two_directions.py",        # Two-direction mass-sheet slip bookkeeping: per-system implied slips, counter-direction bounds, negative-slip census
    "step_061_backreaction_lens_solve.py",        # Coupled scalar+lens solve: alpha(phi) = Psi_phi evaluated on the GLAFIC map; derived channel bound
    "step_062_disformal_lens_path.py",            # Disformal delay on lens paths: correct GW170817->B0 bound transfer (replaces step_58 per-length transfer)
    "step_063_nfw_deprojection.py",               # NFW+galaxy deprojection of GLAFIC kappa map: decisive disformal B0 under the measured halo profile
    "step_064_two_branch_backreaction_solve.py",  # Selected-sector stress tensor lensing solve: exact static-branch rho_phi = -P, anisotropic-LOS bookkeeping, scalar/phantom column ratio
    "step_68_full_fermat_delay_closure.py",       # Complete dipole-invariant sigma=1 Fermat time-delay closure (SN Refsdal + SN 2025wny)
    "step_69_imf_baryon_sensitivity.py",            # IMF / baryon-normalization sensitivity of the Einstein-ring mass decomposition
    "step_99_sympy_lensing_audit.py",               # First-principles SymPy symbolic lensing contract audit
    "step_20_external_completeness_synthesis.py", # Completeness-aware Tier-A significance synthesis from steps 16+19
]

def run_step(step_script):
    """Run a single python script step and stream its output to console and log file."""
    script_path = STEPS_DIR / step_script
    log_path = PROJECT_ROOT / "logs" / f"{step_script.replace('.py', '')}.log"
    
    if not script_path.exists():
        print_status(f"Script not found: {script_path}", "ERROR")
        return False
        
    print(f"\n{'='*70}")
    print(f"RUNNING: {step_script}")
    print(f"LOG: {log_path}")
    print(f"{'='*70}\n")
    
    try:
        with open(log_path, "w") as log_file:
            # Use Popen to stream output to both console and file
            process = subprocess.Popen(
                [sys.executable, str(script_path)],
                stdout=subprocess.PIPE,
                stderr=subprocess.STDOUT,
                text=True,
                bufsize=1
            )
            
            # Stream output
            for line in process.stdout:
                sys.stdout.write(line)
                log_file.write(line)
                
            process.wait()
            
        if process.returncode != 0:
            print_status(f"Pipeline stopped at {step_script} due to error. See {log_path}", "ERROR")
            return False
            
        return True
    except Exception as e:
        print_status(f"Failed to execute {step_script}: {e}", "ERROR")
        return False

def main():
    print_status("TEP-LENS PIPELINE INITIATED", "TITLE")
    
    successful_steps = 0
    failed = False
    for step in STEPS:
        success = run_step(step)
        if success:
            successful_steps += 1
        else:
            failed = True
            break
            
    print(f"\n======================================================================")
    if failed:
        print(f"PIPELINE FAILED (stopped at step {successful_steps + 1}/{len(STEPS)})")
    else:
        print(f"PIPELINE COMPLETE")
    print(f"======================================================================")
    print(f"Steps completed: {successful_steps}/{len(STEPS)}")
    print(f"Results saved to: results/outputs/")
    print(f"Figures saved to: results/figures/")
    
    if failed:
        sys.exit(1)

if __name__ == "__main__":
    main()
