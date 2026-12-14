# Aeolus_Mie_median_filter

Median-filter quality-control (QC) scheme for Aeolus L2B Mie-cloudy wind results (Baseline 16).

## Purpose

This package implements a 2-D nearest-neighbour median filter that identifies
physically plausible Mie-cloudy winds among those flagged as invalid in the 
Aeolus L2B wind product. The 2-D nearest-neighbour search is performed in a 
plane defined by cumulative along-track distance (computed from WGS-84 geodesic 
segments between consecutive DEM intersection points) and range-bin centre altitude.
Three independent criteria are applied to every Mie wind result, regardless of its validity flag:

1. Deviation – the absolute difference between the wind speed and the median
of its k nearest neighbours (in the along-track / altitude plane) exceeds deviation_threshold (m s⁻¹).
2. Variability – the scaled median absolute deviation (MAD) of the 
k neighbour winds exceeds smad_threshold (m s⁻¹).
3. Plausibility – the absolute wind speed exceeds speed_threshold (m s⁻¹).

A wind result is flagged as an outlier if any of the three criteria is violated.
The non-outlier winds that carry the specific invalidation flag QCFlag3 = 128 are
then combined with all winds already flagged as valid in the L2B product to build
an extended "combined" Mie-cloudy wind dataset for error diagnostics.

## Requirements

- Python ≥ 3.9
- [CODA](https://github.com/stcorp/coda) (Community Data Access) library
- [Aeolus CODA definitions](https://github.com/stcorp/codadef-aeolus/)
- An Aeolus L2B `.DBL` file (Baseline 16)

See `requirements.txt` for the full pip-installable dependency list.

## Installation

### Prerequisite: CODA library + definitions

**1. Install the CODA library** (if not already in your environment):

git clone https://github.com/stcorp/coda.git

**2. Clone the Aeolus CODA definitions:**

git clone https://github.com/stcorp/codadef-aeolus.git

**3. Set the environment variable** (in your shell profile or before
running the script):

export CODA_DEFINITION=/path/to/codadef-aeolus
# (on Windows)
set CODA_DEFINITION=D:\path\to\codadef-aeolus

Alternatively, use an existing conda environment where both are already
configured (e.g. `conda activate coda_aeolus`).

### Install this package

pip install -e .

or add the repository root to `PYTHONPATH`.

## Quick start

python examples/run_example.py \
    --l2b AE_RPRO_ALD_U_N_2B_20190914T011647_20190914T033611_0001.DBL \
    --k 15 --dev-thr 8.0 --smad-thr 40.0 --speed-thr 130.0 --track-scale 25.0\
    --output diagnostics.png

The script prints a summary table (counts, random error, gross-error
percentage) and optionally writes a diagnostic PNG plot.

## Using the API

import numpy as np
from aeolus_mie_median_filter import median_filter_qc, scaled_mad, load_aeolus_l2b

# Load an L2B file
L2B = load_aeolus_l2b("path/to/file.DBL")

# Compute along-track coordinate
from aeolus_mie_median_filter.l2b_io import compute_along_track
along_track = compute_along_track(L2B["DEMLat"].values, L2B["DEMLon"].values)

# Run the median filter
outlier_mask, local_median, neighbors = median_filter_qc(
    along_track,
    (L2B["BotAlt"].values + L2B["TopAlt"].values) / 2.0,
    L2B["WindSpeed"].values,
    k=15,
    deviation_threshold=8.0,
    smad_threshold=40.0,
    speed_threshold=130.0,
    track_scale=25.0
)

## QC parameters (defaults)

| Parameter             | Default | Unit   | Description                              |
|-----------------------|---------|--------|------------------------------------------|
| `k`                   | 15      | –      | Number of nearest neighbours             |
| `deviation_threshold` | 8.0     | m s⁻¹  | Max allowed deviation from local median  |
| `smad_threshold`      | 40.0    | m s⁻¹  | Max allowed local scaled MAD             |
| `speed_threshold`     | 130.0   | m s⁻¹  | Max allowed absolute wind speed          |
| `track_scale`         | 25      | -      | Scaling factor of along-track disctance  |

## Combined mask logic

The "combined" wind set used in the diagnostics is defined as:

combined = (validity_flag == 1)
        | (QCFlag3 == 128)  AND  NOT outlier_mask

i.e. all originally valid winds **plus** those originally invalid with "low SNR" flag
(`QCFlag3 = 128`) that survive the median filter.

## Data provenance

- **Input:** ESA Aeolus L2B product, Baseline 16, CODA `.DBL` format.
- **Along-track coordinate:** cumulative WGS-84 geodesic distance between
  consecutive DEM intersection points (via `pyproj.Geod`).
- **Reference wind:** `reference_hlos` from `mie_wind_prod_conf_data`
  (ERA5-based model reference in the L2B product).

## Running the tests

pip install pytest
python -m pytest tests/ -v

The test suite covers the `scaled_mad` and `median_filter_qc` functions
with synthetic data (no L2B file required).

## Project structure

aeolus-mie-median-filter/
├── README.md
├── LICENSE
├── requirements.txt
├── requirements-coda.txt
├── pyproject.toml
├── CITATION.cff
├── median_filter/
│   ├── __init__.py
│   ├── median_filter.py
│   └── l2b_io.py
├── examples/
│   └── run_example.py
└── tests/
    └── test_median_filter.py

## License

MIT – see [LICENSE](LICENSE).

## Citation

If you use this code in a publication, please cite:

> Lux, O.: *Median-filter QC scheme for Aeolus L2B Mie-cloudy wind
> results*, version 1.0.0, Zenodo,
> https://doi.org/10.5281/zenodo.XXXXXXX, 2026.

## Author

**Oliver Lux** – German Aerospace Center (DLR)
ORCID: [0000-0003-1491-0323](https://orcid.org/0000-0003-1491-0323)