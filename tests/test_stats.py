import numpy as np
import pytest

from ypylib import stats


def test_ecdf_is_sorted_and_ends_at_one():
    x, y = stats.ecdf([3, 1, 2])
    assert list(x) == [1, 2, 3]
    assert y[-1] == pytest.approx(1.0)


def test_bias_and_rmse():
    t = np.array([1.0, 2.0, 3.0])
    p = t + 2
    assert stats.bias(t, p) == pytest.approx(2.0)
    assert stats.rmse(t, p) == pytest.approx(2.0)


def test_normalise_range():
    out = stats.normalise([2, 4, 6])
    assert out.min() == 0 and out.max() == 1


def test_running_mean_constant_series():
    assert np.allclose(stats.running_mean(np.ones(10), 3), 1.0)
