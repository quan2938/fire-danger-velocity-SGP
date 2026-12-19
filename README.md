# Fire-danger velocity in the Southern Great Plains

These R scripts reproduce the analyses behind Figures 1–4 and S1–S9 in *Climate Warming Drives Geographic Expansion of Fire Danger Toward Humid Region* by Quan Zhang, Jia Yang, Hao Shi, Xiaohao Jiao and Chris Zou.

We tracked changes in extreme fire danger across the Southern Great Plains (SGP) of the United States from 1980 to 2024. We estimated how fast the zone of extreme fire danger shifted eastward and how much each of five meteorological drivers contributed to that shift. Using wildfire records from 1984 to 2024, we compared trends in fire density across longitude bands. We also examined how the eastward shift exposed more of the wildland–urban interface (WUI) in the central and eastern SGP to extreme fire danger.

We measured extreme fire danger using **BI95**, the 95th percentile of daily Burning Index (BI) values for each grid cell and year. We calculated daily BI with the [National Fire Danger Rating System, version 4.0 (NFDRS4)](https://github.com/firelab/NFDRS4).

The analysis uses daily BI from [seven scenarios](#scenarios). The factual scenario uses observed meteorological conditions. In five counterfactual scenarios, we removed the long-term trend in air temperature, actual vapor pressure, wind speed, precipitation or shortwave radiation, one variable at a time, before calculating BI. In the sixth counterfactual, we removed the trends in all five variables together.

The [Zenodo dataset](https://zenodo.org/records/25401290) provides the precomputed daily BI files for all seven scenarios. Section 2.4 of the paper and Text S3 of the supporting information describe how we constructed the counterfactual scenarios.

## Getting started

1. Download both [input archives](#input-files) from [Zenodo](https://doi.org/10.5281/zenodo.25401290) and extract them alongside `FireVelocity.Rproj`.
2. Open [FireVelocity.Rproj](FireVelocity.Rproj) in RStudio and install the [R packages](#r-packages).
3. Open [Step 1.1](code/01_velocity/step1.1_compute_bi95_vocc.R), set `scenario_id <- "dom"` at the top, save and click **Source**. Repeat for the six [counterfactual scenarios](#scenarios).
4. Source Steps 1.2 through 1.6, then Step 2 and Steps 3.1 through 3.4. The [script guide](#script-guide) lists the dependencies for each step.

Each script loads [00_config.R](code/00_config.R) and creates its output directories as needed. Keep the project root as the working directory. Run each script in a fresh R session to avoid carrying objects or package settings between steps. Repeating a run replaces the corresponding outputs.

For a partial run, use the shortest sequence below.

| Target | Run in order |
| --- | --- |
| Figure 1 and Figures S2–S4 | 1.1 for all seven scenarios → 1.2 → 1.4 |
| Figure 2 | Step 2 alone |
| Figure 3 | 1.1 for all seven scenarios → 1.2 and 1.3 → 1.5 |
| Figure 4 and Figures S6–S7 | 1.1 for `dom` → 3.1 → 3.2 |
| Figure S1 | 1.1 for `dom` → 1.6 |
| Figure S5 | 1.1 for all seven scenarios → 1.2 |
| Figure S8 | 1.1 for `dom` → 3.1 → 3.3 |
| Figure S9 | 1.1 for `dom` → 3.1 → 3.4 |

## R packages

The study analysis used R 4.6.2. Install missing packages once. The second command installs the VoCC revision used in the analysis.

```r
install.packages(c(
  "terra", "raster", "ncdf4", "sf", "ggplot2", "dplyr", "tidyr",
  "lubridate", "cowplot", "ggspatial", "scales", "trend", "remotes"
))
remotes::install_github(
  "JorGarMol/VoCC@0bfd857d837114eeb7004da588e6de1cb8092e3c",
  upgrade = "never"
)
```

## Input files

The [Zenodo dataset](https://zenodo.org/records/25401290) contains two archives. Extract both into the same directory so that their contents share one `NFDRS_BI/` folder. If your archive utility creates a folder named after each ZIP, move the two `NFDRS_BI/` folders to the project root and merge them.

| Download | Size | Contents |
| --- | ---: | --- |
| [BI_1980-2024.zip](https://zenodo.org/records/25401290/files/BI_1980-2024.zip?download=1) | 1.76 GB | Daily BI for 45 years and seven scenarios |
| [SGP_spatial_inputs.zip](https://zenodo.org/records/25401290/files/SGP_spatial_inputs.zip?download=1) | 150.6 MB | Study boundary, wildfire points and WUI polygons |

The paths below are relative to the project root. Keep the original filenames, including spaces and capitalization. For each shapefile, keep the matching `.dbf`, `.shx`, `.prj` and any other companion files in the same directory.

```text
NFDRS_BI/
├── BI_1980_dom.nc
├── BI_1980_dom_detrendT.nc
├── ...
├── BI_2024_dom_detrendAll.nc
├── boundary/
│   └── sgp.shp
├── fire/
│   └── MTBS_wildfire_points_sgp_1984-2024.shp
└── wui/
    └── SILVIS lab WUI 4th_sgp_onlyWUI.shp
```

| Input | Required content | Used by |
| --- | --- | --- |
| Daily BI | One NetCDF file named `BI_<year>_<scenario>.nc` per year and scenario, with daily layers in variable `bi` on the native NLDAS grid. The full run uses 45 years × 7 scenarios = 315 files. | 1.1 |
| SGP boundary | Study-area polygons with a defined CRS. Step 2 uses `STATE_NAME` for Kansas, Oklahoma and Texas. | Velocity analysis and maps, wildfire analysis, WUI maps |
| Wildfire points | Monitoring Trends in Burn Severity (MTBS) wildfire ignition points for the SGP, with ignition date in `ig_date`. Use the regional subset because the band counts use the supplied points. | 2 |
| WUI polygons | SILVIS Lab polygons for the SGP. The fields `WUIFLAG199`, `WUIFLAG200`, `WUIFLAG201` and `WUIFLAG202` represent the 1990, 2000, 2010 and 2020 censuses. Classes 1 and 2 count as WUI. | 3.1 |

The study used [NLDAS-2 forcing](https://ldas.gsfc.nasa.gov/nldas/v2/forcing) and [LANDFIRE fuel data](https://landfire.gov/data/FullExtentDownloads) to produce the BI inputs. Wildfire records came from [MTBS](https://burnseverity.cr.usgs.gov/direct-download) and WUI data from the [SILVIS Lab](https://silvis.forest.wisc.edu/data/wui-change/). These links identify the source products. Reproducing the published values requires the prepared BI files, boundary and regional subsets listed above.

### Scenarios

Step 1.1 processes one scenario per run. Change only `scenario_id` when switching scenarios. All seven sets of NetCDF files belong directly in `NFDRS_BI/`.

| `scenario_id` | Meteorological forcing |
| --- | --- |
| `dom` | Factual forcing with observed trends retained |
| `dom_detrendT` | Air temperature trend removed |
| `dom_detrendM` | Actual vapor pressure trend removed |
| `dom_detrendW` | Wind speed trend removed |
| `dom_detrendP` | Precipitation trend removed |
| `dom_detrendS` | Shortwave radiation trend removed |
| `dom_detrendAll` | Trends in all five drivers removed together |

## Script guide

### Step 1. Fire-danger velocity and attribution

| Script | Inputs and calculation | Outputs |
| --- | --- | --- |
| [1.1 Compute annual BI95 and velocity](code/01_velocity/step1.1_compute_bi95_vocc.R) | Calculates annual BI95 on the native grid, reprojects it by bilinear interpolation to CONUS Albers (EPSG:5070) and masks it to the SGP. Estimates the linear temporal trend, spatial gradient, velocity and direction. | Per-scenario rasters and summaries in `intermediate/velocity/<scenario>/`. Only `dom` also saves annual rasters, period means, contours, arrows and time series. |
| [1.2 Decompose eastward velocity](code/01_velocity/step1.2_decompose_eastward_velocity.R) | Uses all seven runs of 1.1. Compares velocity calculated with each scenario's own gradient against velocity calculated with the factual gradient. | **Figure S5**, `common_valid_mask.tif`, `common_mask_scenario_summary.csv` and `supp_gradient_sensitivity.csv` |
| [1.3 Attribute BI95 trends](code/01_velocity/step1.3_attribute_bi95_trends.R) | Subtracts each counterfactual trend from the factual trend using the seven trend rasters from 1.1. | Six `Contribution_BI95_Trend_*.tif` rasters and `bi95_trend_contribution_summary.csv` |
| [1.4 Plot velocity and isopleths](code/01_velocity/step1.4_plot_bi95_velocity.R) | Uses the factual layers from 1.1 and the mask from 1.2. Maps velocity and BI95 contours, summarizes direction and tracks contour longitude. | **Figure 1** (velocity, direction and 75th-percentile longitude), **S2** (regional mean BI95), **S3** (contours at 55 and 65) and **S4** (50th- and 90th-percentile longitude) |
| [1.5 Plot driver contributions](code/01_velocity/step1.5_plot_driver_attribution.R) | Combines the velocity estimates from 1.2 with the trend maps and summaries from 1.3. | **Figure 3** and `figure3.csv` |
| [1.6 Plot trend and gradient](code/01_velocity/step1.6_plot_bi95_trend_gradient.R) | Maps the factual BI95 ordinary least squares trend and spatial gradient from 1.1. | **Figure S1** |

Steps 1.2, 1.3 and 1.5 write their intermediate files to `intermediate/attribution/`. Steps 1.2 and 1.3 can run in either order. Their masks differ because velocity requires valid gradients and directions as well as temporal trends.

Figure 1a uses the factual grid. Figure 1b uses the seven-scenario mask from 1.2. In Figures 1c, S2 and S4, the red line uses Sen's slope and the median intercept. Shading shows pointwise 95% confidence intervals from 2,000 residual bootstrap samples. The annotations report Sen's slope and the Mann–Kendall p-value.

### Step 2. Wildfire activity

[Step 2](code/02_wildfire/step2_fire_sgp_slope.R) uses only the SGP boundary and MTBS ignition points. It counts fires in 1° longitude bands from 1984 to 2024, includes years with zero fires and divides counts by the land area of each band within the SGP. It fits a linear trend to annual fire density and reports the change per decade.

**Figure 2** shows ignition locations by period, trends with 95% confidence intervals, and annual fires per 1,000 km². Panels b and c omit the marginal bands centered at 106.5°W, 94.5°W and 93.5°W.

### Step 3. WUI exposure

Step 3 uses the 45 projected annual rasters from Step 1.1 for `dom`, stored as `intermediate/velocity/dom/annual_p95_<year>.tif`. Run 3.1 once, then run the three plotting scripts in any order.

| Script | Inputs and calculation | Outputs |
| --- | --- | --- |
| [3.1 Estimate WUI exposure](code/03_wui_exposure/step3.1_wui_exposure.R) | Matches each polygon centroid to a BI95 cell and identifies the first WUI census year. Fits annual BI95 against year for complete cell series and estimates when the fitted trend crosses 60, 58 and 62. | `intermediate/wui/wui_polygons.gpkg` and `intermediate/wui/wui_exposure.rds` |
| [3.2 Plot exposure by threshold](code/03_wui_exposure/step3.2_plot_wui_exposure.R) | Uses the exposure RDS, annual grid and boundary. Maps the dominant exposure period by WUI area in each cell, compares exposure pathways and relates crossing year to longitude. | **Figure 4** (60), **Figure S6** (58) and **Figure S7** (62) |
| [3.3 Plot area-weighted BI95](code/03_wui_exposure/step3.3_plot_wui_weighted_bi95.R) | Uses cell IDs and polygon areas from the RDS with annual BI95. Applies the same WUI footprint across years, without filtering by exposure threshold. | **Figure S8**, annual WUI-area-weighted BI95 and its linear trend |
| [3.4 Map individual polygons](code/03_wui_exposure/step3.4_plot_wui_polygons.R) | Joins the threshold-60 crossing years from the RDS to the polygons from 3.1 and plots them against the SGP boundary. | **Figure S9**, exposure periods at polygon scale |

Exposure starts in the later of the first WUI census year and the fitted threshold-crossing year. Step 3.1 reports and excludes polygons whose centroids fall outside the grid or in cells with no BI95 observations. In Figures 4, S6 and S7, panel b extrapolates the observed 2020–2024 catching-up area to a full decade. Panel c uses longitude in degrees and reports Spearman's ρ for catching-up cells.

## Output locations and checks

| Directory | Files |
| --- | --- |
| `figures/main/` | `Figure1` through `Figure4`, each in PNG and PDF |
| `figures/supplementary/` | `FigureS1` through `FigureS8` in PNG and PDF, plus `FigureS9.png` |
| `intermediate/` | Reusable velocity, attribution and WUI results |

With the study inputs, Step 1.2 retained 6,622 cells for velocity comparisons and Step 1.3 retained 6,632 cells for trend attribution. The common-mask mean eastward velocity was 1.65 km yr⁻¹. Step 2 counted 2,448 fires. At a BI95 threshold of 60, Step 3 found 8,439 km² of exposed WUI out of 71,786 km² (11.8%). These values provide checks for a new run.

## Citation

Use [CITATION.cff](CITATION.cff) to cite the analysis code. Include the Git commit or release tag you used. Cite the input data separately:

Zhang, Q., Yang, J., Shi, H., Jiao, X., & Zou, C. (2026). *Southern Great Plains Burning Index Data, 1980–2024* (Version 1) [Data set]. Zenodo. [https://doi.org/10.5281/zenodo.25401290](https://doi.org/10.5281/zenodo.25401290)

## License

The analysis code is available under the [MIT License](LICENSE). The Zenodo dataset is licensed under [Creative Commons Attribution 4.0 International](https://creativecommons.org/licenses/by/4.0/).
