import copy

import pytest

from compare import MAX_SD, PAIRED, classify_diff, is_paired, max_sd, paired_sd, task_sd

REF_SCORES = [0.50, 0.60, 0.40, 0.55, 0.45]


def _result(scores: list[float], version: str = "0.1.7", data_hash: str = "h") -> dict:
    return {
        "primomics_version": version,
        "data": {"files": {"d001/expression.h5ad": {"hash": data_hash}}},
        "per_task": [{"task_id": "t1", "repeat_scores": scores}],
    }


def test_is_paired_when_everything_matches():
    ref = _result(REF_SCORES)
    assert is_paired(ref, _result([s + 0.1 for s in REF_SCORES]), "t1")


@pytest.mark.parametrize(
    "var",
    [
        _result(REF_SCORES, version="0.1.8"),
        _result(REF_SCORES, data_hash="other"),
        _result(REF_SCORES[:3]),
    ],
)
def test_not_paired_on_mismatch(var):
    assert not is_paired(_result(REF_SCORES), var, "t1")


def test_constant_offset_has_zero_paired_sd_but_positive_max_sd():
    var = [s + 0.1 for s in REF_SCORES]
    assert paired_sd(REF_SCORES, var) == pytest.approx(0)
    assert max_sd(REF_SCORES, var) > 0.05


def test_task_sd_falls_back_to_max_sd():
    ref = _result(REF_SCORES)
    var = copy.deepcopy(ref)
    assert task_sd(ref, var, "t1")[1] == PAIRED
    var["primomics_version"] = "other"
    sd, mode = task_sd(ref, var, "t1")
    assert mode == MAX_SD
    assert sd == pytest.approx(max_sd(REF_SCORES, REF_SCORES))


def test_classify_diff_threshold():
    assert classify_diff(0.10, 0.04) == "REAL+"
    assert classify_diff(-0.10, 0.04) == "REAL-"
    assert classify_diff(0.08, 0.04) == "noise"
