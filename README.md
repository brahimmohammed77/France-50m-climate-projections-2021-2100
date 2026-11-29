# High-resolution (50 m) climate change projections for Metropolitan France (2021-2100)

This repository contains the R and Python scripts used to produce high-resolution (50 m) monthly climate projections for Metropolitan France, including Corsica (2021-2100), from CMIP6 models. The workflow downscales CHELSA V2.1 (~1 km) climate-change anomalies onto the DIGITALIS V3 (50 m) topoclimatic baseline (1981-2010).

These scripts accompany the data paper:

Brahim M, Piedallu C and Serra-Diaz JM. A High-Resolution Dataset of Downscaled Climate Change Projections to Topoclimates across Metropolitan France (2021-2100). Environmental Data Science (under review).

Dataset: https://doi.org/10.20350/digitalCSIC/22661


## Workflow

1. `GCM_ranking_mean_FR.R` (R): evaluation of four CMIP6 GCMs against Meteo-France station observations (2015-2023) and GCM ranking (Section 2.2, Tables 1-2, Figure 2).
2. CHELSA pre-processing (R, available from the authors upon request): extraction, mosaicking, clipping to France (5 km buffer) and reprojection to Lambert-93 (EPSG:2154).
3. Anomaly computation (R, available from the authors upon request): monthly anomalies relative to 1981-2010 (absolute differences, in degrees C or mm, for all variables).
4. Interpolation benchmark (R, available from the authors upon request): comparison of six interpolation methods on 11 benchmark tiles (Table 3).
5. `Downscaling_tiles_gaussian.R` (R): Gaussian kernel interpolation of the anomalies onto a 50 m grid, by tile.
6. `mosaicking_climatology.py` (Python): mosaicking of the tiles and addition of the anomalies to the DIGITALIS 1981-2010 baseline.


## 1. GCM evaluation and ranking (GCM_ranking_mean_FR.R)

Inputs:

- CHELSA values extracted at station locations: `extractions_points/<GCM>/<ssp>/<var>/<var>_<GCM>_<ssp>.csv`
- Meteo-France observations: `variables_separees/donnees_<TM|TN|TX|RR>.csv`

Method:

- Observations and model values are averaged over the same stations to obtain national monthly means for 2015-2023.
- Bias and RMSE are computed for each variable and scenario.
- RMSE and absolute bias are min-max normalised across GCMs (0 = best, 1 = worst) and averaged.
- The tas, tasmin and tasmax scores are averaged into one temperature score, so that temperature and precipitation have equal weight in the overall score.
- A rank-based points system (RMSE rank: 4 points = best, 1 point = worst) is provided as a sensitivity test.

Outputs:

- `model_metrics_*.csv` (Table 2)
- `model_scores_*.csv` (Figure 2)
- `model_overall_ranking_*.csv` (Table 1)


## 5. Gaussian kernel downscaling (Downscaling_tiles_gaussian.R)

- Each 50 m cell is the weighted mean of the surrounding CHELSA anomaly values (centres of the ~1 km cells), with Gaussian weights w = exp(-d^2 / (2 * sigma^2)).
- Parameters: sigma_value = 500 m, nmax_points = 12 nearest values, search radius = 3 * sigma = 1.5 km.
- Tiles are interpolated with a 2.5 km buffer, then clipped to their unbuffered extent.
- Input: `.dat` files with columns `x y valeur` (Lambert-93 coordinates, anomaly x 100), one file per month.
- Output: one GeoTIFF per tile in `<output>/<YYYY_MM>/`. The output prefix (`pr_`) must be changed for each variable.


## 6. Mosaicking and baseline integration (mosaicking_climatology.py)

- Tiles are merged and aligned to the DIGITALIS reference grid (`<var>_8110_<month>.tif`).
- The anomaly is added to the baseline: final = anomaly + baseline.
- Both the baseline and the anomalies are stored x 100, so the sum is directly rounded to int32.
- Input folders are expected to be named `anomaly_<var>_<YYYY>_<MM>...`. Rename the output folders of step 5 accordingly, or adapt `INPUT_DIR` and the folder pattern.


## Output format

- File name: `<variable>_<year>_<month>_<model>_<scenario>.tif`
- Projection: EPSG:2154 (Lambert-93), resolution 50 m
- Data type: int32, nodata = -9999
- Values are stored x 100: divide by 100 to obtain degrees C or mm.

Variables:

- `tas`: monthly mean of daily mean air temperature (degrees C)
- `tasmax`: monthly mean of daily maximum air temperature (degrees C)
- `tasmin`: monthly mean of daily minimum air temperature (degrees C)
- `pr`: monthly precipitation total (mm)

GCMs: GFDL-ESM4, IPSL-CM6A-LR, MRI-ESM2-0.
Scenarios: SSP3-7.0, SSP5-8.5.


## Requirements

R (>= 4.3): dplyr, tidyr, purrr, readr, stringr, tibble, lubridate, sf, terra, raster, sp, Rcpp, parallel (pryr is optional, for memory monitoring).

Python (>= 3.10): rasterio, numpy, pyproj (multiprocessing, glob and pathlib are part of the standard library).


## Changelog

v1.1 (revision):

- Fixed the GCM evaluation script. In v1.0, the file pattern for mean temperature (`^tas`) also selected the `tasmin` and `tasmax` files, which inflated the tas RMSE values. The pattern is now `^tas_`, and the script stops if duplicated dates are found. The corrected values do not change the selected GCMs.
- Added the normalised scoring scheme (RMSE + absolute bias, equal weight for temperature and precipitation).


## Citation

If you use these scripts, please cite the paper above and the dataset (https://doi.org/10.20350/digitalCSIC/22661).


## Authors (CRediT)

- Mohammed Brahim: Conceptualization, Methodology, Software, Data Curation, Analysis, Visualization, Writing - Original Draft
- Christian Piedallu: Supervision, Methodology, Resources, Review and Editing
- Josep M. Serra-Diaz: Conceptualization, Funding Acquisition, Supervision, Review and Editing


## License

This code is released under the MIT License (see `LICENSE`).
