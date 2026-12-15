# TEP-LENS Scripts

## Full pipeline

```bash
python scripts/steps/run_all_steps.py
```

Runs all 59 canonical steps (`step_00` ingestion through `step_20` external completeness synthesis), including the SN 2025wny measured-baseline update (`step_36b`) and the action-derived delay solve (`step_36c`). The full list is the `STEPS` constant in `run_all_steps.py`.

## Step modules

Individual steps live in `scripts/steps/`. See `run_all_steps.py` for the canonical list.

## Site build

```bash
cd site && npm ci && npm run build:markdown
```

Builds the static site and generates `D19-TEP-LENS-v0.5-Lisboa.md` (copied to `manuscripts/`).
