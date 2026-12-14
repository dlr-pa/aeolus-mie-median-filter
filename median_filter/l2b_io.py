"""Helpers for loading Aeolus L2B (.DBL) files via CODA."""

from __future__ import annotations

import os
from pathlib import Path

import numpy as np
import xarray as xr
from pyproj import Geod

__all__ = ["load_aeolus_l2b", "compute_along_track"]


def load_aeolus_l2b(
    l2b_path: str | Path,
    coda_definitions: str | None = None,
) -> xr.Dataset:
    """
    Open an Aeolus L2B .DBL file and return a curated xarray.Dataset.

    Parameters
    ----------
    l2b_path : str or Path
        Path to the CODA .DBL file.
    coda_definitions : str, optional
        Path to the cloned ``codadef-aeolus`` directory
        (https://github.com/stcorp/codadef-aeolus/).
        If *None*, the environment variable ``CODA_DEFINITION``
        is used.

    Returns
    -------
    xr.Dataset
        All variables indexed by ``result``:

        - ``Time``, ``StartTime``, ``StopTime`` : datetime64
        - ``WindSpeed``, ``Reference``, ``EstErr`` : float (m s⁻¹)
        - ``ObsType``, ``Validity``, ``RangeBin``, ``QCFlag3`` : int
        - ``TopAlt``, ``BotAlt`` : float (km)
        - ``StartLat``, ``StopLat``, ``CoGLat``,
          ``StartLon``, ``StopLon``, ``CoGLon`` : float (deg)
        - ``DEMLat``, ``DEMLon`` : float (deg)

    Raises
    ------
    FileNotFoundError
        If *l2b_path* does not exist.
    EnvironmentError
        If ``CODA_DEFINITION`` is not set and *coda_definitions* is *None*.
    """
    import coda  # local import so the module can be imported without CODA

    l2b_path = Path(l2b_path)
    if not l2b_path.exists():
        raise FileNotFoundError(f"L2B file not found: {l2b_path}")

    # Ensure CODA definitions are set
    if coda_definitions is not None:
        os.environ["CODA_DEFINITION"] = str(coda_definitions)
    elif "CODA_DEFINITION" not in os.environ:
        raise EnvironmentError(
            "CODA_DEFINITION environment variable is not set. "
            "Clone the Aeolus definitions and set the variable:\n"
            "  git clone https://github.com/stcorp/codadef-aeolus.git\n"
            "  export CODA_DEFINITION=/path/to/codadef-aeolus\n"
            "Or pass coda_definitions=… explicitly."
        )

    data = coda.open(str(l2b_path))

    # --- Fetch all needed variables ---
    mie_time_start     = coda.fetch(data, "mie_geolocation", -1, "windresult_geolocation", "datetime_start")
    mie_time_stop      = coda.fetch(data, "mie_geolocation", -1, "windresult_geolocation", "datetime_stop")
    mie_wind_velocity  = coda.fetch(data, "mie_hloswind", -1, "windresult", "mie_wind_velocity") / 100.0
    mie_wind_reference = coda.fetch(data, "mie_wind_prod_conf_data", -1, "mie_wind_qc", "reference_hlos") / 100.0
    mie_obs_type       = coda.fetch(data, "mie_hloswind", -1, "windresult", "observation_type")
    mie_wind_validity  = coda.fetch(data, "mie_hloswind", -1, "windresult", "validity_flag")
    mie_error_estimate = coda.fetch(data, "mie_wind_prod_conf_data", -1, "mie_wind_qc", "hlos_error_estimate") / 100.0
    mie_range_bin      = coda.fetch(data, "mie_hloswind", -1, "windresult", "which_range_bin")
    mie_lat_start      = coda.fetch(data, "mie_geolocation", -1, "windresult_geolocation", "latitude_start")
    mie_lat_stop       = coda.fetch(data, "mie_geolocation", -1, "windresult_geolocation", "latitude_stop")
    mie_lat_cog        = coda.fetch(data, "mie_geolocation", -1, "windresult_geolocation", "latitude_cog")
    mie_lon_start      = coda.fetch(data, "mie_geolocation", -1, "windresult_geolocation", "longitude_start")
    mie_lon_stop       = coda.fetch(data, "mie_geolocation", -1, "windresult_geolocation", "longitude_stop")
    mie_lon_cog        = coda.fetch(data, "mie_geolocation", -1, "windresult_geolocation", "longitude_cog")
    mie_alt_bottom     = coda.fetch(data, "mie_geolocation", -1, "windresult_geolocation", "altitude_bottom") / 1000.0
    mie_alt_top        = coda.fetch(data, "mie_geolocation", -1, "windresult_geolocation", "altitude_top") / 1000.0
    mie_flags3         = coda.fetch(data, "mie_wind_prod_conf_data", -1, "mie_wind_qc", "flags3")
    mie_lat_dem        = coda.fetch(data, "mie_geolocation", -1, "windresult_geolocation", "lat_of_dem_intersection")
    mie_lon_dem        = coda.fetch(data, "mie_geolocation", -1, "windresult_geolocation", "lon_of_dem_intersection")

    # --- Assemble xarray Dataset ---
    L2B = xr.Dataset()
    L2B["Time"]      = (["result"], mie_time_start)
    L2B["StartTime"] = (["result"], mie_time_start)
    L2B["StopTime"]  = (["result"], mie_time_stop)
    L2B["WindSpeed"] = (["result"], mie_wind_velocity)
    L2B["Reference"] = (["result"], mie_wind_reference)
    L2B["ObsType"]   = (["result"], mie_obs_type)
    L2B["Validity"]  = (["result"], mie_wind_validity)
    L2B["EstErr"]    = (["result"], mie_error_estimate)
    L2B["RangeBin"]  = (["result"], mie_range_bin)
    L2B["TopAlt"]    = (["result"], mie_alt_top)
    L2B["BotAlt"]    = (["result"], mie_alt_bottom)
    L2B["StartLat"]  = (["result"], mie_lat_start)
    L2B["StopLat"]   = (["result"], mie_lat_stop)
    L2B["CoGLat"]    = (["result"], mie_lat_cog)
    L2B["StartLon"]  = (["result"], mie_lon_start)
    L2B["StopLon"]   = (["result"], mie_lon_stop)
    L2B["CoGLon"]    = (["result"], mie_lon_cog)
    L2B["QCFlag3"]   = (["result"], mie_flags3)
    L2B["DEMLat"]    = (["result"], mie_lat_dem)
    L2B["DEMLon"]    = (["result"], mie_lon_dem)

    coda.close(data)
    return L2B


def compute_along_track(dem_lat: np.ndarray, dem_lon: np.ndarray) -> np.ndarray:
    """
    Compute cumulative along-track distance (km) from DEM intersections.

    The distance between consecutive DEM intersection points is computed
    using the WGS-84 ellipsoid (via ``pyproj.Geod``) and accumulated.
    NaN segments (e.g. where a DEM intersection is missing) are treated
    as zero distance.

    Parameters
    ----------
    dem_lat : (n,) array
        Latitude of DEM intersection points (deg).
    dem_lon : (n,) array
        Longitude of DEM intersection points (deg).

    Returns
    -------
    (n,) array
        Cumulative along-track distance in km (first element = 0).

    Raises
    ------
    ValueError
        If *dem_lat* and *dem_lon* have different lengths or fewer
        than 2 points.
    """
    dem_lat = np.asarray(dem_lat, dtype=float)
    dem_lon = np.asarray(dem_lon, dtype=float)

    if len(dem_lat) != len(dem_lon):
        raise ValueError(
            f"dem_lat and dem_lon must have equal length "
            f"(got {len(dem_lat)} and {len(dem_lon)})."
        )
    if len(dem_lat) < 2:
        raise ValueError("At least 2 DEM intersection points are required.")

    g = Geod(ellps="WGS84")
    _, _, dist_m = g.inv(
        dem_lon[:-1], dem_lat[:-1],
        dem_lon[1:], dem_lat[1:],
    )
    dist_km = np.nan_to_num(dist_m, nan=0.0) / 1000.0
    return np.concatenate([[0.0], np.cumsum(dist_km)])