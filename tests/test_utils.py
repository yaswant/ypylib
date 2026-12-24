from datetime import datetime

import matplotlib as mpl
import numpy as np
import pytest

from ypylib import utils


def test_doy2ymd():
    assert utils.doy2ymd(2024, 60) == datetime(2024, 2, 29)


def test_nearest():
    arr = [1, 5, 9]
    assert utils.nearest(arr, 6) == 5
    assert utils.nearest(arr, 8, location=True) == (2, 9)


def test_pct2num():
    assert utils.pct2num("25%") == pytest.approx(0.25)


def test_bit_helpers():
    assert utils.testBit(0b100, 2) == 4
    assert utils.setBit(0, 1) == 2
    assert utils.clearBit(0b11, 0) == 2
    assert utils.toggleBit(0b10, 1) == 0


def test_reverse_cmap_reverses_colours():
    cmap = mpl.colormaps["viridis"]
    rev = utils.reverse_cmap(cmap)
    assert np.allclose(rev(0.0), cmap(1.0))


def test_modify_cmap_accepts_name():
    cmap = utils.modify_cmap([0], [(1, 1, 1, 0.5)], in_cmap="gray")
    assert cmap.N == mpl.colormaps["gray"].N
