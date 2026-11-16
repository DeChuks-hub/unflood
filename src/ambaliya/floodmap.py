"""Water and flood maps from radar backscatter, and the masks used to compare with the model.

Open water is smooth, so it reflects the radar pulse away from the satellite and looks dark;
land scatters some energy back. We therefore call a pixel water when its backscatter (in dB)
is below a threshold. The threshold comes from Otsu's method: within the low-lying zone,
where both water and land are common, the histogram has two peaks, and Otsu picks the value
that best separates them (it maximises the variance between the two classes).

Known blind spots of this approach (reported, not hidden):

* flooded vegetation and flooded built-up areas can look bright, not dark (double bounce),
  so floods under trees or among buildings are missed;
* wind or rain can roughen water so that it looks like land;
* dry sand and smooth surfaces can look dark like water.
"""

from __future__ import annotations

import numpy as np


def otsu_threshold(values: np.ndarray, bins: int = 256) -> float:
    """Otsu (1979): the threshold maximising the between-class variance of a histogram."""
    v = values[np.isfinite(values)]
    hist, edges = np.histogram(v, bins=bins)
    centres = 0.5 * (edges[:-1] + edges[1:])
    w0 = np.cumsum(hist)  # pixels at or below each bin
    w1 = w0[-1] - w0
    m0 = np.cumsum(hist * centres)
    mu0 = np.divide(m0, w0, out=np.zeros_like(m0, dtype=float), where=w0 > 0)
    mu1 = np.divide(m0[-1] - m0, w1, out=np.zeros_like(m0, dtype=float), where=w1 > 0)
    between = w0 * w1 * (mu0 - mu1) ** 2
    return float(centres[np.argmax(between)])


def to_db(linear: np.ndarray) -> np.ndarray:
    with np.errstate(divide="ignore", invalid="ignore"):
        return 10.0 * np.log10(linear)


def median_filter_db(db: np.ndarray, size: int = 3) -> np.ndarray:
    """Speckle reduction that keeps edges: a size x size median, ignoring missing pixels."""
    from scipy.ndimage import median_filter

    filled = np.where(np.isfinite(db), db, np.nanmedian(db))
    out = median_filter(filled, size=size)
    out[~np.isfinite(db)] = np.nan
    return out


def height_above_river(dem: np.ndarray, river: np.ndarray) -> np.ndarray:
    """Height of each cell above its nearest river cell (a simple stand-in for HAND).

    HAND (height above nearest drainage) follows flow paths; here "nearest" is straight-line
    distance, which is adequate in wide, flat valleys like these.
    """
    from scipy.ndimage import distance_transform_edt

    if not river.any():
        raise ValueError("no river cells")
    _, (iy, ix) = distance_transform_edt(~river, return_indices=True)
    return dem - dem[iy, ix]


def aggregate_fraction(mask: np.ndarray, factor: int) -> np.ndarray:
    """Fraction of True cells in each factor x factor block (for moving to a coarser grid)."""
    ny, nx = mask.shape
    if ny % factor or nx % factor:
        raise ValueError("shape must be divisible by the factor")
    return mask.reshape(ny // factor, factor, nx // factor, factor).mean(axis=(1, 3))
