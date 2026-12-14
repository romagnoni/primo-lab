"""Plot category score vs number of PCA components, with HVG as a reference line.

Usage: uv run python plot_sweep.py [--out results/pca_sweep.png]
Reads results/pca{k}.json for each k in K and results/hvg.json.
"""

import argparse
import json
from pathlib import Path

import matplotlib.pyplot as plt

K = [5, 10, 20, 50, 200]
RESULTS = Path("results")
SERIES = "#257de0"
REFERENCE = "#666666"
TEXT = "#191919"
GRID = "#e6e6e6"


def category_means(path: Path) -> dict[str, tuple[float, str]]:
    data = json.loads(path.read_text())
    return {c: (v["mean"], v["metric"]) for c, v in data["categories"].items()}


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--out", default=str(RESULTS / "pca_sweep.png"))
    args = parser.parse_args()

    hvg = category_means(RESULTS / "hvg.json")
    sweep = [category_means(RESULTS / f"pca{k}.json") for k in K]

    fig, axes = plt.subplots(1, len(hvg), figsize=(3.2 * len(hvg), 3.4))
    for ax, (cat, (ref, metric)) in zip(axes, hvg.items()):
        scores = [s[cat][0] for s in sweep]
        ax.axhline(ref, color=REFERENCE, lw=1.5, ls="--", zorder=1)
        ax.plot(K, scores, color=SERIES, lw=2, marker="o", ms=6, zorder=2)
        ax.set_xscale("log")
        ax.set_xticks(K, [str(k) for k in K])
        ax.minorticks_off()
        lo, hi = min(scores + [ref]), max(scores + [ref])
        pad = 0.15 * (hi - lo) or 0.05
        ax.set_ylim(lo - pad, hi + pad)
        ax.text(
            K[-1], ref, "HVG-1200", color=REFERENCE, fontsize=8, ha="right", va="bottom"
        )
        ax.annotate(
            "PCA",
            (K[0], scores[0]),
            xytext=(0, 8),
            textcoords="offset points",
            color=SERIES,
            fontsize=8,
            ha="center",
        )
        ax.set_title(f"{cat.replace('_', ' ')}\n({metric})", fontsize=10, color=TEXT)
        ax.set_xlabel("PCA components (k)", fontsize=9, color=TEXT)
        ax.grid(axis="y", color=GRID, lw=0.8)
        ax.tick_params(colors=TEXT, labelsize=8)
        for side in ("top", "right"):
            ax.spines[side].set_visible(False)
    axes[0].set_ylabel("category mean score", fontsize=9, color=TEXT)
    fig.suptitle(
        "Plain PCA, unit-sphere scoring: score vs k (primo-eval 0.1.7)",
        fontsize=11,
        color=TEXT,
    )
    fig.text(
        0.01,
        0.01,
        "Perturbation datasets have 36 and 23 samples, so k=50 and k=200 are both "
        "capped at n-1 components there. Category means only; see compare.py for "
        "per-task noise.",
        fontsize=7,
        color=REFERENCE,
    )
    fig.tight_layout(rect=(0, 0.04, 1, 1))
    fig.savefig(args.out, dpi=150)
    print("wrote", args.out)


if __name__ == "__main__":
    main()
