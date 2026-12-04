import numpy as np
import pytest

from msi.data.bags import build_bag


def test_long_patient_subsampled_without_duplicates():
    f = np.arange(100)[:, None].astype("f4")
    bag, u = build_bag(f, 24, 0)
    assert bag.shape == (24, 1) and u == 24 and len(set(bag[:, 0])) == 24


def test_short_patient_keeps_every_tile_and_is_flagged():
    f = np.arange(5)[:, None].astype("f4")
    bag, u = build_bag(f, 24, 0)
    assert bag.shape == (24, 1) and u == 5 and set(bag[:, 0]) == set(range(5))


def test_deterministic_and_seed_dependent():
    f = np.random.default_rng(0).normal(size=(80, 3))
    assert np.array_equal(build_bag(f, 24, 1)[0], build_bag(f, 24, 1)[0])
    assert not np.array_equal(build_bag(f, 24, 1)[0], build_bag(f, 24, 2)[0])


def test_zero_tiles_raises():
    with pytest.raises(ValueError):
        build_bag(np.zeros((0, 4)), 24, 0)
