"""Core median-filter QC functions for Aeolus Mie-cloudy winds."""

from __future__ import annotations

import numpy as np
from scipy.spatial import KDTree

__all__ = ["scaled_mad", "median_filter_qc"]


def scaled_mad(values: np.ndarray) -> float:
    """
    Compute the scaled median absolute deviation.

    Parameters
    ----------
    values : array-like
        1-D array of values (NaNs are ignored).

    Returns
    -------
    float
        Scaled MAD = 1.4826 × median(|x – median(x)|).
    """
    values = np.asarray(values, dtype=float)
    if values.size == 0:
        raise ValueError("values must not be empty.")
    return float(np.nanmedian(np.abs(values - np.nanmedian(values))) * 1.4826)


def median_filter_qc(
    along_track: np.ndarray,
    center_alt: np.ndarray,
    wind: np.ndarray,
    k: int = 15,
    deviation_threshold: float = 8.0,
    smad_threshold: float = 40.0,
    speed_threshold: float = 130.0,
    track_scale: float = 25.0,
) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    """
    Flag wind-speed outliers using a 2-D nearest-neighbour median filter.

    Three independent criteria are evaluated for each point:

    1. |wind – local_median| > ``deviation_threshold``
    2. local Scaled_MAD > ``smad_threshold``
    3. |wind| > ``speed_threshold``

    A point is flagged as an outlier if **any** criterion is violated.

    Parameters
    ----------
    along_track : (n,) array
        Along-track coordinate (km).
    center_alt : (n,) array
        Range-bin centre altitude (km).
    wind : (n,) array
        Along-track wind speed (m s⁻¹).
    k : int, default 15
        Number of nearest neighbours to consider.
    deviation_threshold : float, default 8.0
        Maximum allowed deviation from local median (m s⁻¹).
    smad_threshold : float, default 40.0
        Maximum allowed local scaled MAD (m s⁻¹).
    speed_threshold : float, default 130.0
        Maximum allowed absolute wind speed (m s⁻¹).
    track_scale : float, default 25.0
        Divisor applied to ``along_track`` before the KDTree query.
        Scales the along-track axis so that it is comparable in
        magnitude to the altitude axis (both in km), ensuring the
        2-D neighbourhood is not dominated by along-track distance
        alone.  Set to 1.0 for no scaling.

    Returns
    -------
    outlier_mask : (n,) bool array
        True where the point is flagged as an outlier.
    local_median : (n,) float array
        Median wind speed of the *k* nearest neighbours.
    neighbors : (n, k) int array
        Indices of the *k* nearest neighbours for each point.

    Raises
    ------
    ValueError
        If input arrays have mismatched lengths, ``k < 1``, or the
        number of points does not exceed ``k``.
    """
    along_track = np.asarray(along_track, dtype=float)
    center_alt = np.asarray(center_alt, dtype=float)
    wind = np.asarray(wind, dtype=float)

    if not (len(along_track) == len(center_alt) == len(wind)):
        raise ValueError(
            f"Input arrays must have equal length "
            f"(got {len(along_track)}, {len(center_alt)}, {len(wind)})."
        )
    if k < 1:
        raise ValueError(f"k must be >= 1 (got {k}).")
    if len(wind) <= k:
        raise ValueError(
            f"Number of points ({len(wind)}) must exceed k ({k})."
        )

    # Scale along-track to be comparable to altitude (both in km)
    points = np.column_stack((along_track / track_scale, center_alt))
    tree = KDTree(points)

    # Query k+1 neighbours (includes self), then drop the self-index
    _, idxs = tree.query(points, k=k + 1)
    neighbors = idxs[:, 1:]

    # Compute local median and scaled MAD for each point's neighbourhood
    local_median = np.empty(len(wind))
    local_smad = np.empty(len(wind))
    for i, nbr in enumerate(neighbors):
        local_median[i] = np.median(wind[nbr])
        local_smad[i] = scaled_mad(wind[nbr])

    # Apply the three outlier criteria
    deviation_outlier = np.abs(wind - local_median) > deviation_threshold
    smad_outlier = local_smad > smad_threshold
    speed_outlier = np.abs(wind) > speed_threshold

    # Combined outlier mask (any criterion violated → outlier)
    outlier_mask = deviation_outlier | smad_outlier | speed_outlier
    return outlier_mask, local_median, neighbors