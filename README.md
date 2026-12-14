# Multiscale environmental outliers improve local interpolation of subsoil pH in the Lower Hunter Valley

We used 506 soil profiles and eleven environmental covariates to assess whether multiscale local outliers (MLO) improve prediction of pH at 60–100 cm depth.

## Reproducing the figures and tables

Extract the archive and open `00_run_all.R` in RStudio. Click **Source** to set the working directory to the script folder and reproduce Figures 3 and 5–12, Tables 1–5 and the 25 m pH map. From a terminal, run `Rscript 00_run_all.R`.

Run `Rscript 00_run_all.R --refit` in a separate copy to refit all 33 candidates and repeat the permutation analysis. Individual profile and grid predictions can vary slightly when refitting the initial MLO-Cubist models.

We used R 4.4.2 with `data.table`, `Rcpp`, `sf`, `terra`, `ggplot2`, `patchwork`, `scales`, `ragg`, `systemfonts` and `qpdf`. The MOSI calculation requires a C++ compiler.

For model fitting we used `caret` 7.0-1, `randomForest` 4.7-1.2, `ranger` 0.17.0, `Cubist` 0.4.4, `xgboost` 1.7.8.1, `gbm` 2.2.2 and `glmnet` 4.1-8.

## Analysis files

The main folder contains the analysis scripts. The source data are in `raw data/` and `Shapefiles/`. The scripts write figures to `figs/`, tables to `tables/` and model results to `results/`.

| File | Analysis | Manuscript output |
| --- | --- | --- |
| `00_run_all.R` | Runs the analyses and draws the figures in sequence. | Figures 3 and 5–12, Tables 1–5 |
| `01_precompute_mosi.R` | Matches profiles to grid cells and calculates the multiscale outlier strength index (MOSI). | Table 1 and data for Figure 7 |
| `mosi.cpp` | Sums standardised departures above 2 and below −2 separately for each radius. | MOSI values in Figure 7 |
| `02_main_analysis.R` | Compares paired models, ranks 33 candidates by spatial validation and exports the selected map. | Tables 2 and 5. Inputs for Figures 5, 6, 8, 9 and 12 |
| `02_sensitivity_analysis.R` | Compares radius increments and model selection rules. Permutes random forest predictor groups. | Table 4 and data for Figures 10 and 11 |
| `04_map_diagnostics.R` | Summarises sampling distances and paired errors by pH quintile and spatial block. | Figure 6 and Table 3 |

## Figures

Each figure in `figs/` is supplied as a PDF and a 600 dpi PNG.

| Figure | Script | Content |
| --- | --- | --- |
| 3 | `03_main_plot.R` | Observed pH distribution and profile spacing |
| 5 | `03_main_plot.R` | Validation folds and distances to training profiles |
| 6 | `04_map_diagnostics.R` | Survey coverage and paired errors by observed pH quintile |
| 7 | `03_main_plot.R` | Signed MOSI for elevation, TWI and NDVI |
| 8 | `03_main_plot.R` | Paired RMSE differences |
| 9 | `03_main_plot.R` | Observed pH and held-out Cubist predictions |
| 10 | `03_main_plot.R` | Random forest permutation effects by covariate and radius |
| 11 | `03_main_plot.R` | Sensitivity to the radius increment |
| 12 | `03_main_plot.R` | Cubist and selected elastic-net pH maps |

## Source data

The profile and grid data come from the [ithir collection](https://github.com/brendo1001/ithir/tree/0990956ec33dc5f8647f4266c651493f00a08ee5). Coordinates are in metres in WGS 84 / UTM zone 56S (EPSG:32756).

| File | Contents |
| --- | --- |
| `raw data/HunterValley_pH_all11.csv` | Profile coordinates, subsoil pH and focal covariates. |
| `raw data/HunterValley_grid_covariates_25m.csv` | Cell centres and covariates for 33,252 valid cells. |
| `Shapefiles/HunterValley_grid_25m.*` | Grid polygons (`.shp`), attributes (`.dbf`), index (`.shx`), projection (`.prj`) and character encoding (`.cpg`). |

## Tables and model results

| File in `tables/` | Manuscript table |
| --- | --- |
| `Table_1_data_and_predictors.csv` | 1. Focal covariates and their ranges at the profiles |
| `Table_2_nested_validation.csv` | 2. Pooled performance under the three validation designs |
| `Table_3_spatial_blocks.csv` | 3. Survey coverage and Cubist errors by spatial block |
| `Table_4_scale_and_selection.csv` | 4. Radius increments and nested model selection |
| `Table_5_deployment_candidates.csv` | 5. Spatial validation scores and mapped pH ranges |

| File in `results/` | Contents |
| --- | --- |
| `mosi_points_100m.csv` | 154 signed descriptors per profile at radii of 100–700 m. |
| `heldout_predictions.csv` | Observed pH, held-out predictions and fold assignments. |
| `model_settings.csv` | Initial and revised tuning grids for the six regression methods. |
| `cv_tuning.csv` | Selected settings and mean fold RMSE for each candidate and split. |
| `validation_metrics.csv` | Paired performance under initial and revised tuning. |
| `rf_permutation.csv` | Changes in RMSE after permuting covariate and radius groups. |
| `grid_predictions.csv` | Predictions for all 33 candidates at each grid cell. |
| `selected_pH_25m.tif` | Selected 25 m pH map in Figure 12c. |
| `nearest_distances.csv` | Distance summaries for map cells and withheld profiles. |
| `quintile_errors.csv` | Paired prediction errors by observed pH quintile. |
| `beyond_observed_range.csv` | Cells with predicted pH outside the observed range. |

## Authorship

The data, code and documentation are shared anonymously for peer review. The authors’ names and affiliations will be added to this record when the accepted article is published.

## License

[![License: CC BY 4.0](https://img.shields.io/badge/License-CC_BY_4.0-lightgrey.svg)](https://creativecommons.org/licenses/by/4.0/)

The original datasets, research outputs and documentation in this repository are licensed under the Creative Commons Attribution 4.0 International License (CC BY 4.0).

Third-party datasets remain subject to their original licensing terms.

Please cite the associated publication when using these materials.
