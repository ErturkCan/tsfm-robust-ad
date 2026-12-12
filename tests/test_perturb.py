import numpy as np
import pytest

from tsfm_robust import detectors, perturb
from tsfm_robust.data import parse_name

T, C, S = 600, 6, 200


@pytest.fixture
def X():
    rng = np.random.default_rng(0)
    return rng.normal(size=(T, C)) * np.arange(1, C + 1) + 5


@pytest.mark.parametrize("name,level", [("noise", 0.2), ("dropout", 0.5), ("missing", 0.2), ("shift", 5)])
def test_train_segment_untouched(X, name, level):
    Xp = perturb.apply(name, X, S, seed=1, level=level)
    assert np.array_equal(Xp[:S], X[:S])
    assert not np.array_equal(Xp[S:], X[S:])
    assert Xp.shape == X.shape and not np.isnan(Xp).any()


def test_deterministic_per_seed(X):
    a = perturb.apply("dropout", X, S, seed=3, level=0.5)
    b = perturb.apply("dropout", X, S, seed=3, level=0.5)
    c = perturb.apply("dropout", X, S, seed=4, level=0.5)
    assert np.array_equal(a, b)
    assert not np.array_equal(a, c)


def test_dropout_modes(X):
    z = perturb.channel_dropout(X, S, np.random.default_rng(0), rate=0.5, mode="zero")
    dead = [c for c in range(C) if np.all(z[S:, c] == 0)]
    assert len(dead) == 3
    f = perturb.channel_dropout(X, S, np.random.default_rng(0), rate=0.5, mode="freeze")
    for c in dead:  # same rng -> same channels
        assert np.all(f[S:, c] == X[S - 1, c])


def test_noise_scaled_by_train_std(X):
    Xp = perturb.gaussian_noise(X, S, np.random.default_rng(0), sigma=0.5)
    ratio = (Xp[S:] - X[S:]).std(axis=0) / X[:S].std(axis=0)
    assert np.allclose(ratio, 0.5, atol=0.1)


def test_missing_rate_roughly_right(X):
    Xp = perturb.missing_blocks(X, S, np.random.default_rng(0), rate=0.2, block_len=20)
    changed = (Xp[S:] != X[S:]).mean()
    assert 0.12 < changed < 0.3  # ffill keeps a few equal values


def test_one_liners_find_a_spike(X):
    X = X.copy()
    X[400:405, 2] += 40
    for fn in (detectors.moving_variance, detectors.squared_diff):
        s = fn(X, S)
        assert s.shape == (T,)
        assert 398 <= int(np.argmax(s)) <= 450


def test_parse_name():
    m = parse_name("032_GHL_id_1_Sensor_tr_50000_1st_65001.csv")
    assert m == {"dataset": "GHL", "domain": "Sensor", "train_end": 50000, "first_anomaly": 65001}
