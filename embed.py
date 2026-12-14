import argparse
from pathlib import Path

import anndata as ad
import numpy as np
import pandas as pd
from sklearn.decomposition import PCA

DATA = Path.home() / "code" / "primo-data"


def cpm(X: np.ndarray) -> np.ndarray:
    """Counts per million: scale each sample (row) to sum to 1e6."""
    return X / X.sum(axis=1, keepdims=True) * 1e6


def select_top_variable_genes(x: np.ndarray, n_genes: int) -> np.ndarray:
    """Keep the n_genes columns with highest variance, in original column order."""
    if n_genes >= x.shape[1]:
        return x
    top = np.argsort(x.var(axis=0), kind="stable")[::-1][:n_genes]
    return x[:, np.sort(top)]


def standardize_genes(x: np.ndarray) -> np.ndarray:
    """Z-score each gene (column). Constant genes become 0."""
    sd = x.std(axis=0)
    centered = x - x.mean(axis=0)
    return np.divide(centered, sd, out=np.zeros_like(centered), where=sd > 0)


def embed(
    X: np.ndarray,
    n_components: int = 50,
    top_genes: int | None = None,
    scale: bool = False,
    reconstruct: bool = False,
) -> np.ndarray:
    """X: samples x genes raw counts.

    Returns samples x components, or with reconstruct the centered rank-k
    reconstruction Z @ V^T, samples x genes (after any gene filter).
    """
    x = np.log2(cpm(X) + 1)
    if top_genes is not None:
        x = select_top_variable_genes(x, top_genes)
    if scale:
        x = standardize_genes(x)
    n_comp = min(n_components, X.shape[0] - 1)
    pca = PCA(n_components=n_comp, random_state=0)
    z = pca.fit_transform(x)
    if reconstruct:
        return z @ pca.components_
    return z


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--n-components", type=int, default=50)
    parser.add_argument("--top-genes", type=int, default=None)
    parser.add_argument("--scale", action="store_true", help="z-score each gene")
    parser.add_argument(
        "--reconstruct",
        action="store_true",
        help="output the centered rank-k reconstruction Z @ V^T in gene space",
    )
    parser.add_argument("--name", default="pca50", help="submission_<name>.parquet")
    return parser.parse_args()


def main() -> None:
    args = parse_args()
    frames = []
    for path in sorted(DATA.glob("d*/expression.h5ad")):
        adata = ad.read_h5ad(path)
        X = adata.X.toarray() if hasattr(adata.X, "toarray") else adata.X
        Z = embed(
            np.asarray(X, dtype=np.float64),
            n_components=args.n_components,
            top_genes=args.top_genes,
            scale=args.scale,
            reconstruct=args.reconstruct,
        )
        df = pd.DataFrame(Z, columns=[f"e{i}" for i in range(Z.shape[1])])
        df.insert(0, "sample_id", adata.obs_names.to_list())
        df.insert(0, "dataset_id", path.parent.name)
        frames.append(df)
        print(path.parent.name, X.shape, "->", Z.shape)

    submission = pd.concat(frames, ignore_index=True)
    Path("results").mkdir(exist_ok=True)
    submission.to_parquet(f"results/submission_{args.name}.parquet", index=False)
    print("total:", submission.shape)


if __name__ == "__main__":
    main()
