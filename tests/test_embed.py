import numpy as np
from sklearn.decomposition import PCA

from embed import cpm, embed, select_top_variable_genes, standardize_genes


def _counts(seed: int = 0) -> np.ndarray:
    rng = np.random.default_rng(seed)
    return rng.poisson(lam=20, size=(8, 100)).astype(np.float64)


def test_cpm_rows_sum_to_one_million():
    X = _counts()
    np.testing.assert_allclose(cpm(X).sum(axis=1), 1e6)


def test_cpm_invariant_to_sequencing_depth():
    X = _counts()
    np.testing.assert_allclose(cpm(X), cpm(3 * X))


def test_select_top_variable_genes_picks_planted_columns():
    rng = np.random.default_rng(1)
    x = rng.normal(0, 0.1, size=(20, 10))
    x[:, [2, 7]] = rng.normal(0, 5, size=(20, 2))
    out = select_top_variable_genes(x, 2)
    np.testing.assert_array_equal(out, x[:, [2, 7]])


def test_select_top_variable_genes_keeps_all_when_too_few_genes():
    x = _counts()
    assert select_top_variable_genes(x, 1000).shape == x.shape


def test_standardize_genes_zero_mean_unit_sd():
    z = standardize_genes(_counts())
    np.testing.assert_allclose(z.mean(axis=0), 0, atol=1e-12)
    np.testing.assert_allclose(z.std(axis=0), 1)


def test_standardize_genes_constant_column_is_zero():
    x = _counts()
    x[:, 0] = 5.0
    z = standardize_genes(x)
    assert not np.isnan(z).any()
    np.testing.assert_array_equal(z[:, 0], 0)


def test_embed_caps_components_at_n_samples_minus_one():
    assert embed(_counts(), n_components=200).shape == (8, 7)


def test_embed_defaults_match_log_cpm_pca50():
    rng = np.random.default_rng(2)
    X = rng.poisson(lam=20, size=(60, 100)).astype(np.float64)
    expected = PCA(n_components=50, random_state=0).fit_transform(np.log2(cpm(X) + 1))
    np.testing.assert_allclose(embed(X), expected)


def test_full_rank_reconstruction_equals_centered_input():
    X = _counts()
    x_log = np.log2(cpm(X) + 1)
    out = embed(X, n_components=X.shape[0] - 1, reconstruct=True)
    np.testing.assert_allclose(out, x_log - x_log.mean(axis=0), atol=1e-10)


def test_reconstruction_has_rank_k_in_filtered_gene_space():
    rng = np.random.default_rng(3)
    X = rng.poisson(lam=20, size=(30, 100)).astype(np.float64)
    out = embed(X, n_components=5, top_genes=40, reconstruct=True)
    assert out.shape == (30, 40)
    assert np.linalg.matrix_rank(out) == 5
