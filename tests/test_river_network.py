"""Tools that turn satellite water maps into a model river: paths, channels, burn depth, reaches."""

import itertools
import math

import numpy as np
from scipy.ndimage import label

from ambaliya import lokoja
from ambaliya.geo import Grid


def test_least_cost_path_follows_the_cheap_corridor_and_is_four_connected():
    cost = np.full((20, 20), 100.0)
    for k in range(20):  # a cheap diagonal staircase
        cost[k, k] = 1.0
        if k + 1 < 20:
            cost[k, k + 1] = 1.0
    path = lokoja.least_cost_path(cost, (0, 0), (19, 19))
    assert path[0] == (0, 0) and path[-1] == (19, 19)
    for (r0, c0), (r1, c1) in itertools.pairwise(path):
        assert abs(r1 - r0) + abs(c1 - c0) == 1  # 4-connected steps
    assert sum(cost[p] for p in path) == len(path)  # never left the corridor


def test_contiguous_run_picks_the_run_around_the_centre():
    mask = np.array([0, 1, 1, 0, 0, 1, 1, 1, 0], bool)
    assert lokoja._contiguous_run(mask, 6) == (5, 8)
    assert lokoja._contiguous_run(mask, 0) == (1, 3)


def test_burn_depth_inverts_mannings_equation():
    q, w, s, n = 8000.0, 1000.0, 1.5e-4, 0.03
    h = lokoja.burn_depth(q, w, s, n)
    assert math.isclose(w * h ** (5 / 3) * math.sqrt(s) / n, q, rel_tol=1e-12)


def test_channel_network_joins_a_broken_river_and_falls_downstream():
    ny, nx = 40, 30
    z = np.full((ny, nx), 50.0)
    occ = np.zeros((ny, nx))
    col = 15
    z[:, col] = 40.0 - 0.1 * np.arange(ny)  # river surface falling southwards
    occ[:, col] = 1.0
    z[20, col] = 41.0  # a DEM bump on the river, which must not dam it
    wide = occ > 0.5
    wide[10:13, col] = False  # a gap in the satellite channel (a sandbar)
    channel, surface, paths = lokoja.channel_network(
        z, occ, wide, [(0, col)], (ny - 1, col), dx=90.0, min_width=200.0
    )
    _, n = label(channel)
    assert n == 1 and channel[0, col] and channel[-1, col]
    levels = [surface[p] for p in paths[0]]
    assert all(b <= a for a, b in itertools.pairwise(levels))  # never rises
    assert channel.sum(axis=1).min() >= 3  # at least min_width wide (200 m at 90 m: 3 cells)


def test_grid_resolution_and_coarsening():
    g = Grid("EPSG:32632", 1000.0, 9000.0, 360.0, 10, 20)
    f = g.with_resolution(90.0)
    assert f.shape == (80, 40) and f.bounds == g.bounds
    assert f.coarsen(4) == g
    x, y = g.centres()
    assert x[0] == 1180.0 and y[0] == 8820.0 and y[-1] < y[0]
    assert Grid.from_json(g.to_json()) == g
