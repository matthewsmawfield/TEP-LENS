# TEP-LENS Scripts

## Full pipeline

```bash
python scripts/steps/run_all_steps.py
```

Runs the ordered analysis in `run_all_steps.py`, including the post-measurement SN 2025wny update (Step 36b). The external-ingestion steps may require live data access.

## Step modules

Individual steps live in `scripts/steps/`. See `run_all_steps.py` for the canonical list.

Run the analysis regression tests with `python -m pytest`.

## Site build

```bash
cd site && npm ci && npm run build:markdown
```

Generates `manuscripts/19manuscript-tep-lens.md`.
