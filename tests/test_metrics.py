import math

import numpy as np
import pytest

from ambaliya import floodmap, metrics


def test_scores_on_a_hand_counted_example():
    obs = np.array([[1, 1, 0, 0], [1, 0, 0, 0]], bool)
    sim = np.array([[1, 0, 1, 0], [1, 0, 0, 0]], bool)
    s = metrics.scores(sim, obs)
    assert (s.hits, s.misses, s.false_alarms, s.correct_negatives) == (2, 1, 1, 4)
    assert s.csi == pytest.approx(2 / 4)
    assert s.hit_rate == pytest.approx(2 / 3)
    assert s.false_alarm_ratio == pytest.approx(1 / 3)
    assert s.bias == pytest.approx(3 / 3)
    assert s.accuracy == pytest.approx(6 / 8)


def test_perfect_and_empty_predictions():
    obs = np.zeros((5, 5), bool)
    obs[1:3, 1:4] = True
    assert metrics.scores(obs, obs).csi == 1.0
    empty = metrics.scores(np.zeros_like(obs), obs)
    assert empty.csi == 0.0 and empty.hit_rate == 0.0 and math.isnan(empty.false_alarm_ratio)


def test_accuracy_rewards_a_useless_model_but_csi_does_not():
    """Why we report CSI: predicting 'no flood' everywhere scores 99% accuracy here."""
    obs = np.zeros((100, 100), bool)
    obs[:10, :10] = True  # 1% of the domain floods
    s = metrics.scores(np.zeros_like(obs), obs)
    assert s.accuracy == pytest.approx(0.99)
    assert s.csi == 0.0


def test_excluded_cells_do_not_count():
    obs = np.array([1, 1, 0, 0], bool)
    sim = np.array([1, 0, 1, 0], bool)
    valid = np.array([True, False, False, True])
    s = metrics.scores(sim, obs, valid)
    assert (s.hits, s.misses, s.false_alarms, s.correct_negatives) == (1, 0, 0, 1)
    cats = metrics.category_map(sim, obs, valid)
    assert list(cats) == [metrics.HIT, metrics.EXCLUDED, metrics.EXCLUDED, metrics.CORRECT_NEGATIVE]


def test_otsu_finds_the_gap_between_two_populations():
    rng = np.random.default_rng(1)
    water = rng.normal(-22, 1.5, 20000)
    land = rng.normal(-9, 2.0, 60000)
    t = floodmap.otsu_threshold(np.r_[water, land])
    assert -18.5 < t < -13.5


def test_height_above_river_is_zero_on_the_river():
    dem = np.add.outer(np.zeros(5), np.arange(6.0))  # rises to the east
    river = np.zeros((5, 6), bool)
    river[:, 0] = True
    hand = floodmap.height_above_river(dem, river)
    np.testing.assert_allclose(hand[:, 0], 0)
    np.testing.assert_allclose(hand[:, 5], 5)


def test_aggregate_fraction():
    m = np.zeros((6, 6), bool)
    m[:3, :3] = True
    m[3, 3] = True
    f = floodmap.aggregate_fraction(m, 3)
    np.testing.assert_allclose(f, [[1.0, 0.0], [0.0, 1 / 9]])
