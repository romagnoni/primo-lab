import numpy as np

from embed import cpm


def _counts(seed: int = 0) -> np.ndarray:
    rng = np.random.default_rng(seed)
    return rng.poisson(lam=20, size=(8, 100)).astype(np.float64)


def test_cpm_rows_sum_to_one_million():
    X = _counts()
    np.testing.assert_allclose(cpm(X).sum(axis=1), 1e6)


def test_cpm_invariant_to_sequencing_depth():
    X = _counts()
    np.testing.assert_allclose(cpm(X), cpm(3 * X))
