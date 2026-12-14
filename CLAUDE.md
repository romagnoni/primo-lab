# primo-lab

Embeddings of bulk RNA-seq for the PRIMO benchmark. `embed.py` writes `results/submission_*.parquet`.

## Data
- `~/code/primo-data`: 44 bulk datasets of raw counts. Read-only: never modify it.
- Never use the labels in `~/code/primo-data/public_tasks` when building embeddings. That is leakage.

## Scoring
Run from `~/code/primo-eval` (pinned v0.1.7), with absolute paths:

    uv run primo evaluate <abs path to parquet> --modality bulk-rna -o <abs path to json>

Raw gene features (like HVG) need `--representation gene_space`. Embeddings don't.

## Comparing results
- Baselines: `results/hvg.json` (HVG-1200, the reference) and `results/pca50.json`.
- Compare per category against HVG.
- A difference below about 2x a task's sd is noise. Say so.

## Checks
    uv run ruff check .
    uv run ruff format .

## Git
- Before creating a branch, pull main.
