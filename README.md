# primo-lab

A learning project: regaining hands-on practice with agentic coding on a public benchmark.
Experiments with simple embeddings of bulk RNA-seq on the
[PRIMO](https://huggingface.co/spaces/PRIMOmics/primo-eval) omics benchmark, scored
locally on its 16 public bulk-RNA tasks with primo-eval v0.1.7. I investigated why a PCA embedding (log2 CPM + PCA-50) scores below the benchmark's HVG-1200
baseline, which is just the log2 CPM of the 1,200 most variable genes. The answer
appears to lie in the way the benchmark's probe scales features, and not in information lost
by PCA. None of the variants here beats the HVG baseline, the best one roughly
matching it.

## Finding

The benchmark's linear probe standardizes every feature before fitting ridge or L2
logistic regression. Principal components are uncorrelated, so standardizing them
whitens them. All components then enter the penalty on an equal footing, so the low-variance, mostly noisy ones count as much as the leading ones. HVG genes stay correlated
after standardizing, so ridge still shrinks the low-variance directions, which acts
like a soft, variance-weighted PCA.

Two results support this:

- **Rank-50 reconstruction.** Mapping the 50 PCs back to the 1,200-gene space
  (Z·Vᵀ) carries the same 50-dimensional information as PCA-50 without
  decorrelated features. It scores about the same as HVG in every category.
- **Number of components.** With plain PCA, scores peak around k = 10–20 and fall
  as k grows, since each extra whitened component adds a noise direction.

![Category score vs number of PCA components, with HVG-1200 as a reference line](figures/pca_sweep.png)

The full write-up, with per-task comparisons, is in [EXPERIMENTS.md](EXPERIMENTS.md).

## Results

Category means on the 16 public tasks. All PCA variants start from log2(CPM + 1).
HVG is scored with `--representation gene_space`; the other rows use the default
embedding scoring (each row put on the unit sphere) unless marked.

| Variant | clinical_scores | treatment_outcome | prognosis | endotype | perturbation |
|---|---|---|---|---|---|
| HVG-1200 (reference) | 0.465 | 0.636 | 0.697 | 0.901 | 0.361 |
| PCA-50 | 0.348 | 0.573 | 0.687 | 0.802 | 0.051 |
| PCA-200 | 0.204 | 0.532 | 0.610 | 0.735 | 0.051 |
| Top 1200 genes, then PCA-50 | 0.311 | 0.643 | 0.658 | 0.792 | 0.059 |
| Z-scored genes, then PCA-50 | 0.393 | 0.577 | 0.691 | 0.753 | 0.062 |
| PCA-5 | 0.343 | 0.614 | 0.608 | 0.833 | 0.289 |
| PCA-10 | 0.422 | 0.638 | 0.685 | 0.874 | 0.268 |
| PCA-20 | 0.427 | 0.704 | 0.678 | 0.856 | 0.183 |
| Recon-50 | 0.445 | 0.654 | 0.701 | 0.891 | 0.350 |
| Recon-50, gene_space | 0.452 | 0.662 | 0.702 | 0.898 | 0.361 |

How to read it:

- Each category has only 2–6 tasks, so a gap in the means is not evidence on its
  own. `compare.py` calls a per-task difference real only when it exceeds 2× the sd
  of the paired per-repeat differences; anything smaller is noise.
- Recon-50 vs HVG: a few small real differences in each direction (worse on t024,
  t028, t047; better on t017, t049), the rest noise.
- Perturbation has 2 tasks, with 23 and 36 samples, so PCA-50 and PCA-200 are both
  capped at n − 1 components there.
- The two public endotype tasks are near the ceiling, while the hidden endotype
  tasks on the leaderboard average much lower. Public endotype scores say little
  about the hidden ones (see the calibration section of EXPERIMENTS.md).

## Reproduce

**1. Install.** This repo and primo-eval each use [uv](https://docs.astral.sh/uv/).
Clone them side by side under `~/code`, and pin primo-eval to v0.1.7:

    git clone https://github.com/PRIMOmics/primo-eval ~/code/primo-eval
    cd ~/code/primo-eval && git checkout v0.1.7 && uv sync
    cd ~/code/primo-lab && uv sync

**2. Download the data.** `embed.py` reads `~/code/primo-data`. Download there, and
link it into primo-eval so `primo evaluate` finds it at its default location:

    cd ~/code/primo-eval
    uv run primo download --modality bulk-rna --data-dir ~/code/primo-data
    ln -s ~/code/primo-data primo-data

The embeddings use only the expression matrices, never the labels in
`public_tasks/`.

**3. Embed.** From this repo. Each run writes `results/submission_<name>.parquet`.

| Flag | Default | Effect |
|---|---|---|
| `--n-components K` | 50 | number of PCs (capped at n − 1 per dataset) |
| `--top-genes N` | all | keep the N most variable genes before PCA |
| `--scale` | off | z-score each gene before PCA |
| `--reconstruct` | off | output Z·Vᵀ in gene space instead of the PCs |
| `--name NAME` | pca50 | output file name |

    uv run python embed.py --n-components 20 --name pca20
    uv run python embed.py --top-genes 1200 --reconstruct --name recon50_hvg1200

**4. Score.** From `~/code/primo-eval`, with absolute paths:

    uv run primo evaluate ~/code/primo-lab/results/submission_pca20.parquet \
      --modality bulk-rna -o ~/code/primo-lab/results/pca20.json

Add `--representation gene_space` for gene-level features (HVG, Recon-50 gene_space).
The HVG reference comes from primo-eval's baseline script, scored into
`results/hvg.json`:

    uv run python scripts/baselines.py --modality bulk-rna --out-dir baselines
    uv run primo evaluate baselines/submission_HVG-1200-genes.parquet \
      --modality bulk-rna --representation gene_space -o ~/code/primo-lab/results/hvg.json

**5. Compare.** From this repo, against `results/hvg.json` by default:

    uv run python compare.py results/pca20.json results/pca50.json

`plot_sweep.py` redraws the sweep figure from `results/pca{5,10,20,50,200}.json`
into `results/pca_sweep.png`; copy it to `figures/` to update the committed one.

## Layout

    embed.py         log2 CPM + PCA embeddings, writes results/submission_*.parquet
    compare.py       per-category and per-task comparison against a reference JSON
    plot_sweep.py    score vs number of PCA components
    EXPERIMENTS.md   experiment log, with full tables and reasoning
    figures/         committed figures
    tests/           pytest tests for embed.py and compare.py
    results/         submissions and score JSONs (gitignored, not in the repo)
