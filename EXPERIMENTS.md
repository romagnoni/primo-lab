# Experiments

All scores come from primo-eval v0.1.7 on the 16 bulk-RNA public tasks, compared against HVG-1200 (`results/hvg.json`). The probe runs 10 frozen repeats of 3-fold CV, and every submission uses the same splits. So `compare.py` uses the sd of the paired per-repeat differences, and a task difference counts as real when it exceeds 2× that sd.

## 2026-12-14: Why does PCA-50 trail HVG-1200?

### Hypotheses tested as variants of PCA-50
| Variant | Command | Result vs HVG |
|---|---|---|
| More components (PCA-200) | `--n-components 200` | Worse than PCA-50 in every category; all 6 clinical tasks lose by a real margin |
| Top 1200 variable genes first | `--top-genes 1200` | About the same as PCA-50; one marginal real gain (t017) |
| Z-score genes first | `--scale` | Narrows the clinical gap (−0.07), endotype worse |

None of them closes the gap. Perturbation (about −0.30) and endotype (about −0.10) stay real losses in all three.

### 2×2: representation × scoring normalization (category means)
"sphere" is the default embedding scoring, which L2-normalizes each row. `gene_space` keeps rows as they are.

| Category | HVG gene_space | HVG sphere | PCA-50 sphere | PCA-50 gene_space |
|---|---|---|---|---|
| clinical_scores | 0.465 | 0.463 | 0.348 | 0.356 |
| treatment_outcome | 0.636 | 0.623 | 0.573 | 0.536 |
| prognosis | 0.697 | 0.695 | 0.687 | 0.690 |
| endotype | 0.901 | 0.902 | 0.802 | 0.796 |
| perturbation | 0.361 | 0.361 | 0.051 | −0.072 |

- **Normalization** makes almost no difference: noise for HVG, and noise for PCA except in perturbation, where the sphere *helps* PCA.
- **Representation** explains the gap.

### Explanation: whitening
The probe (`probe.py:138`) standardizes every feature before ridge or L2 logistic regression.
- **PCA-50:** PCs are uncorrelated, so after standardizing they are white, with identity covariance. The penalty then treats PC1 and PC50 the same, the variance ordering is lost, and the low-variance PCs (mostly noise) count as much as PC1.
- **HVG:** the genes stay correlated after per-gene standardizing. Ridge then shrinks along low-variance directions by s²/(s²+α), which acts like a soft, variance-weighted PCA.
- **Consequence:** a submission can't carry a variance prior through column scales, because the probe erases them. Only the choice of directions gets through.

### Test: rank-50 reconstruction Z·Vᵀ in HVG-1200 gene space
Command: `--top-genes 1200 --n-components 50 --reconstruct`. This uses the same 50-dimensional information as PCA-50, but the features are not decorrelated.

| Category | HVG | PCA-50 | recon-50 sphere | recon-50 gene_space |
|---|---|---|---|---|
| clinical_scores | 0.465 | 0.348 | 0.445 | 0.452 |
| treatment_outcome | 0.636 | 0.573 | 0.654 | 0.662 |
| prognosis | 0.697 | 0.687 | 0.701 | 0.702 |
| endotype | 0.901 | 0.802 | 0.891 | 0.898 |
| perturbation | 0.361 | 0.051 | 0.350 | 0.361 |

The gap is essentially closed.
- **Recon-50 vs PCA-50:** real gains in clinical (3 tasks), endotype (2 of 2), perturbation (2 of 2) and t017.
- **Recon-50 vs HVG, on the sphere:** a few small real differences either way. Worse on t024 (−0.054), t028 (−0.027) and t047 (−0.036); better on t017 (+0.060) and t049 (+0.016). Everything else is noise.

**Conclusion:** the gap came from whitening the PCs, not from losing information beyond 50 components.

### Sweep: plain PCA, sphere scoring, k = 5…200
![Category score vs number of PCA components, with HVG-1200 as a reference line](figures/pca_sweep.png)

`plot_sweep.py` writes the plot to `results/pca_sweep.png` (gitignored), and the committed copy is in `figures/`. To redraw it, run `plot_sweep.py` again after the result JSONs are regenerated, then copy the new plot into `figures/`.

| Category | k=5 | k=10 | k=20 | k=50 | k=200 | HVG |
|---|---|---|---|---|---|---|
| clinical_scores | 0.343 | 0.422 | 0.427 | 0.348 | 0.204 | 0.465 |
| treatment_outcome | 0.614 | 0.638 | 0.704 | 0.573 | 0.532 | 0.636 |
| prognosis | 0.608 | 0.685 | 0.678 | 0.687 | 0.610 | 0.697 |
| endotype | 0.833 | 0.874 | 0.856 | 0.802 | 0.735 | 0.901 |
| perturbation | 0.289 | 0.268 | 0.183 | 0.051 | 0.051 | 0.361 |

Fewer components hurt less down to about k = 10–20, and k = 5 is too few for prognosis and clinical. Perturbation improves all the way down to k = 5. That task's datasets have only 23 and 36 samples, so k = 50 and k = 200 are both capped at n − 1 there.

This fits the whitening explanation: each extra whitened PC adds a noise direction that weighs as much as the signal directions.

## 2026-12-14: Leaderboard calibration (public vs hidden tasks)

The HVG-1200-genes baseline on the current bulk-RNA leaderboard, read on 2026-12-14, compared with our local `results/hvg.json`. The board's "Public tasks" switch gives all 59 tasks (on) or the 43 hidden ones (off). The difference in task counts is exactly our 16 public tasks, so the public-only leaderboard score follows from the two boards. Task counts are in brackets.

| Category (metric) | Board, all 59 | Board, hidden (43) | Board, public only (derived) | Local public (16) | Hidden − public |
|---|---|---|---|---|---|
| clinical_scores (Pearson) | 0.472 (20) | 0.475 (14) | 0.465 | 0.465 (6) | +0.010 |
| treatment_outcome (AUROC) | 0.634 (16) | 0.634 (13) | 0.634 | 0.636 (3) | −0.002 |
| prognosis (AUROC) | 0.714 (7) | 0.727 (4) | 0.697 | 0.697 (3) | +0.030 |
| endotype (AUROC) | 0.799 (9) | 0.770 (7) | 0.901 | 0.901 (2) | −0.131 |
| perturbation (centered Spearman) | 0.346 (7) | 0.340 (5) | 0.361 | 0.361 (2) | −0.021 |

- **Local scoring matches the board.** Every category agrees within the board's 3-decimal rounding.
- **Endotype is the caveat.** The two public endotype tasks are near the ceiling (t039 0.873, t043 0.929), while the 7 hidden ones average 0.770. Public endotype results say little about the hidden endotype tasks. For example, recon-50 vs HVG (0.891 vs 0.901) can't be read as hidden-task performance.
- **The other gaps aren't clear differences.** The board gives only category means for hidden tasks, so the 2×sd rule can't be applied. Compared with how much the public tasks vary among themselves within a category (sd 0.17 clinical, 0.08 treatment outcome, 0.04 prognosis, 0.01 perturbation), they come down to which tasks happen to be public. Perturbation is the least certain, with 2 public tasks behind it.
