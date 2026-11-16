"""Scores for comparing a simulated flood map with an observed one.

Each cell is a hit (flooded in both), a miss (observed but not simulated), a false alarm
(simulated but not observed) or a correct negative (dry in both). With A, B and C the counts of
hits, false alarms and misses:

    Critical Success Index   CSI  = A / (A + B + C)        1 is perfect, 0 no skill
    Hit rate                 H    = A / (A + C)            share of the observed flood found
    False-alarm ratio        FAR  = B / (A + B)            share of the simulated flood that is wrong
    Bias                     BIAS = (A + B) / (A + C)      > 1 over-predicts the flooded area

CSI ignores correct negatives on purpose: most of a domain is dry, so plain accuracy
((A + D) / N) looks excellent even for a useless model. See Wing et al. (2017) and Bates et al.
(2021) for these scores in flood-model validation (verify before citing).
"""

from __future__ import annotations

from dataclasses import asdict, dataclass

import numpy as np

HIT, MISS, FALSE_ALARM, CORRECT_NEGATIVE, EXCLUDED = 1, 2, 3, 0, -1


@dataclass(frozen=True)
class Scores:
    hits: int
    misses: int
    false_alarms: int
    correct_negatives: int
    csi: float
    hit_rate: float
    false_alarm_ratio: float
    bias: float
    accuracy: float

    def as_dict(self) -> dict:
        return asdict(self)


def contingency(simulated: np.ndarray, observed: np.ndarray, valid: np.ndarray | None = None):
    """Counts (hits, misses, false alarms, correct negatives) over the valid cells."""
    sim = np.asarray(simulated, dtype=bool)
    obs = np.asarray(observed, dtype=bool)
    if sim.shape != obs.shape:
        raise ValueError("maps must have the same shape")
    v = np.ones(sim.shape, dtype=bool) if valid is None else np.asarray(valid, dtype=bool)
    hits = int(np.sum(sim & obs & v))
    misses = int(np.sum(~sim & obs & v))
    false_alarms = int(np.sum(sim & ~obs & v))
    negatives = int(np.sum(~sim & ~obs & v))
    return hits, misses, false_alarms, negatives


def scores(simulated, observed, valid=None) -> Scores:
    a, c, b, d = contingency(simulated, observed, valid)

    def ratio(num, den):
        return float(num / den) if den else float("nan")

    return Scores(
        hits=a,
        misses=c,
        false_alarms=b,
        correct_negatives=d,
        csi=ratio(a, a + b + c),
        hit_rate=ratio(a, a + c),
        false_alarm_ratio=ratio(b, a + b),
        bias=ratio(a + b, a + c),
        accuracy=ratio(a + d, a + b + c + d),
    )


def category_map(simulated, observed, valid=None) -> np.ndarray:
    """Map of HIT, MISS, FALSE_ALARM, CORRECT_NEGATIVE and EXCLUDED (for figures)."""
    sim = np.asarray(simulated, dtype=bool)
    obs = np.asarray(observed, dtype=bool)
    out = np.full(sim.shape, CORRECT_NEGATIVE, dtype=np.int8)
    out[sim & obs] = HIT
    out[~sim & obs] = MISS
    out[sim & ~obs] = FALSE_ALARM
    if valid is not None:
        out[~np.asarray(valid, dtype=bool)] = EXCLUDED
    return out
