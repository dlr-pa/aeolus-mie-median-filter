"""
Median-filter QC for Aeolus L2B Mie-cloudy winds – example driver.

Usage
-----
    python run_example.py --l2b path/to/file.DBL [--k 15] [--dev-thr 8.0] \
        [--smad-thr 40.0] [--speed-thr 130.0] [--track-scale 25.0] \
        [--output diag.png]

Requires the CODA_DEFINITION environment variable to be set, or pass
--coda-defs.
"""

from __future__ import annotations

import argparse
import sys
from pathlib import Path

import numpy as np

# Allow running from the repo root without installation
sys.path.insert(0, str(Path(__file__).resolve().parent.parent))

from aeolus_mie_median_filter import median_filter_qc, scaled_mad, load_aeolus_l2b
from aeolus_mie_median_filter.l2b_io import compute_along_track


def parse_args() -> argparse.Namespace:
    p = argparse.ArgumentParser(
        description="Run the median-filter QC on an Aeolus L2B file and print diagnostics."
    )
    p.add_argument("--l2b", required=True,
                   help="Path to the Aeolus L2B .DBL file")
    p.add_argument("--coda-defs", default=None,
                   help="Path to cloned codadef-aeolus directory "
                        "(https://github.com/stcorp/codadef-aeolus/)")
    p.add_argument("--k", type=int, default=15,
                   help="Number of nearest neighbours (default 15)")
    p.add_argument("--dev-thr", type=float, default=8.0,
                   help="Deviation threshold, m/s (default 8.0)")
    p.add_argument("--smad-thr", type=float, default=40.0,
                   help="Scaled MAD threshold, m/s (default 40.0)")
    p.add_argument("--speed-thr", type=float, default=130.0,
                   help="Absolute speed threshold, m/s (default 130.0)")
    p.add_argument("--track-scale", type=float, default=25.0,
                   help="Along-track scaling divisor (default 25.0)")
    p.add_argument("--output", default=None,
                   help="Optional path for a diagnostic PNG")
    return p.parse_args()


def gross_error_stats(err: np.ndarray) -> tuple[float, float]:
    """Return (random_error, pct_gross_errors) using modified Z-score."""
    z = np.abs(err - np.nanmedian(err)) / scaled_mad(err)
    pct = np.sum(z > 3.5) / len(err) * 100.0
    return scaled_mad(err), pct


def main() -> None:
    args = parse_args()

    # --- Load L2B ---
    print(f"Loading {args.l2b} …")
    L2B = load_aeolus_l2b(args.l2b, coda_definitions=args.coda_defs)
    print(f"  Total wind results: {len(L2B['WindSpeed'])}")

    # --- Build filters ---
    valid_mask = (L2B["ObsType"].values == 1) & (L2B["Validity"].values == 1)
    all_mask = L2B["ObsType"].values == 1

    # --- Along-track coordinate (km) ---
    dem_lat_all = L2B["DEMLat"].values[all_mask]
    dem_lon_all = L2B["DEMLon"].values[all_mask]
    along_track = compute_along_track(dem_lat_all, dem_lon_all)

    # --- Median filter ---
    center_alt = (L2B["BotAlt"].values[all_mask] + L2B["TopAlt"].values[all_mask]) / 2.0
    wind_all = L2B["WindSpeed"].values[all_mask]

    print(f"\nRunning median filter (k={args.k}, dev={args.dev_thr}, "
          f"smad={args.smad_thr}, speed={args.speed_thr}, "
          f"track_scale={args.track_scale}) …")
    outlier_mask, local_median, neighbors = median_filter_qc(
        along_track, center_alt, wind_all,
        k=args.k,
        deviation_threshold=args.dev_thr,
        smad_threshold=args.smad_thr,
        speed_threshold=args.speed_thr,
        track_scale=args.track_scale,
    )

    # --- Combined mask: valid + (QCFlag3 == 128 & not outlier) ---
    flags3_all = L2B["QCFlag3"].values[all_mask]
    combined_mask = (
        (L2B["Validity"].values[all_mask] == 1)
        | ((flags3_all == 128) & ~outlier_mask)
    )

    # --- Extract arrays for diagnostics ---
    idx_valid = np.where(valid_mask)[0]
    idx_all = np.where(all_mask)[0]
    idx_combined = idx_all[combined_mask]

    wind_valid = L2B["WindSpeed"].values[idx_valid]
    ref_valid = L2B["Reference"].values[idx_valid]
    err_valid = wind_valid - ref_valid

    wind_new = L2B["WindSpeed"].values[idx_combined]
    ref_new = L2B["Reference"].values[idx_combined]
    err_new = wind_new - ref_new

    # --- Statistics ---
    re_valid, ge_valid = gross_error_stats(err_valid)
    re_new, ge_new = gross_error_stats(err_new)

    # --- Print ---
    print("\n" + "=" * 55)
    print(f"  {'':20s} {'Valid':>10s} {'Combined':>10s}")
    print("-" * 55)
    print(f"  {'N winds':20s} {len(wind_valid):10d} {len(wind_new):10d}")
    print(f"  {'Random error (m/s)':20s} {re_valid:10.1f} {re_new:10.1f}")
    print(f"  {'Gross errors (%)':20s} {ge_valid:10.1f} {ge_new:10.1f}")
    print("-" * 55)
    print(f"  {'Recovered (%)':20s} "
          f"{(len(wind_new) - len(wind_valid)) / len(wind_valid) * 100:10.1f}")
    print(f"  {'Δ Random error (m/s)':20s} {re_new - re_valid:10.1f}")
    print(f"  {'Δ Gross errors (%)':20s} {ge_new - ge_valid:10.1f}")
    print("=" * 55)
    
if __name__ == "__main__":
    main()