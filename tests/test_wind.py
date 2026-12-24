import numpy as np
import pytest

from ypylib.wind import ScalarWind


def test_uv_from_northerly_wind():
    u, v = ScalarWind(10.0, 0.0).uv()
    assert u == pytest.approx(0.0, abs=1e-12)
    assert v == pytest.approx(-10.0)


def test_drag_coeff_low_wind_is_constant():
    assert np.allclose(ScalarWind(np.array([1.0, 2.0])).drag_coeff(), 1e-4)
