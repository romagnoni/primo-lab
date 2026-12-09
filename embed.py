from pathlib import Path

import anndata as ad
import numpy as np
import pandas as pd
from sklearn.decomposition import PCA

DATA = Path.home() / "code" / "primo-data"
N_COMPONENTS = 50


def cpm(X: np.ndarray) -> np.ndarray:
    """Counts per million: scale each sample (row) to sum to 1e6."""
    return X / X.sum(axis=1, keepdims=True) * 1e6


def embed(X: np.ndarray) -> np.ndarray:
    """X: samples x genes raw counts. Returns samples x components."""
    x_log = np.log2(cpm(X) + 1)
    n_comp = min(N_COMPONENTS, X.shape[0] - 1)
    pca = PCA(n_components=n_comp, random_state=0)
    return pca.fit_transform(x_log)


def main() -> None:
    frames = []
    for path in sorted(DATA.glob("d*/expression.h5ad")):
        adata = ad.read_h5ad(path)
        X = adata.X.toarray() if hasattr(adata.X, "toarray") else adata.X
        Z = embed(np.asarray(X, dtype=np.float64))
        df = pd.DataFrame(Z, columns=[f"e{i}" for i in range(Z.shape[1])])
        df.insert(0, "sample_id", adata.obs_names.to_list())
        df.insert(0, "dataset_id", path.parent.name)
        frames.append(df)
        print(path.parent.name, X.shape, "->", Z.shape)

    submission = pd.concat(frames, ignore_index=True)
    Path("results").mkdir(exist_ok=True)
    submission.to_parquet("results/submission_pca50.parquet", index=False)
    print("total:", submission.shape)


if __name__ == "__main__":
    main()
