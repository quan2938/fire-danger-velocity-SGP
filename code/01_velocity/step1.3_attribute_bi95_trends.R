# Driver contributions to the BI95 trend (BI/year).

.config <- if (file.exists("code/00_config.R")) "code/00_config.R" else "../00_config.R"
if (!file.exists(.config)) stop("Open FireVelocity.Rproj before running this script.")
source(.config, local = TRUE, chdir = TRUE, encoding = "UTF-8")

library(terra)
if ("projNetwork" %in% getNamespaceExports("terra")) terra::projNetwork(FALSE)
# Contribution = factual trend minus counterfactual trend.
reference_scenario <- "dom"
reference_trend_file <- file.path(velocity_dir, "dom/VoCC_P95_Trend.tif")

out_dir <- attribution_dir

summary_csv <- file.path(attribution_dir, "bi95_trend_contribution_summary.csv")

drivers <- data.frame(
  scenario = c(
    "dom_detrendT",
    "dom_detrendM",
    "dom_detrendW",
    "dom_detrendP",
    "dom_detrendS",
    "dom_detrendAll"
  ),
  driver = c(
    "Temperature",
    "Actual vapour pressure",
    "Wind",
    "Precipitation",
    "Solar radiation",
    "All drivers"
  ),
  code = c("T", "M", "W", "P", "S", "All"),
  panel = c("a", "b", "c", "d", "e", "f"),
  trend_file = c(
    file.path(velocity_dir, "dom_detrendT/VoCC_P95_Trend.tif"),
    file.path(velocity_dir, "dom_detrendM/VoCC_P95_Trend.tif"),
    file.path(velocity_dir, "dom_detrendW/VoCC_P95_Trend.tif"),
    file.path(velocity_dir, "dom_detrendP/VoCC_P95_Trend.tif"),
    file.path(velocity_dir, "dom_detrendS/VoCC_P95_Trend.tif"),
    file.path(velocity_dir, "dom_detrendAll/VoCC_P95_Trend.tif")
  ),
  contribution_file = c(
    file.path(attribution_dir, "Contribution_BI95_Trend_T.tif"),
    file.path(attribution_dir, "Contribution_BI95_Trend_M.tif"),
    file.path(attribution_dir, "Contribution_BI95_Trend_W.tif"),
    file.path(attribution_dir, "Contribution_BI95_Trend_P.tif"),
    file.path(attribution_dir, "Contribution_BI95_Trend_S.tif"),
    file.path(attribution_dir, "Contribution_BI95_Trend_All.tif")
  ),
  stringsAsFactors = FALSE
)

dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

required_files <- c(reference_trend_file, drivers$trend_file)
missing_files <- required_files[!file.exists(required_files)]

if (length(missing_files) > 0) {
  stop(
    paste0(
      "Missing BI95 trend rasters:\n  ",
      paste(missing_files, collapse = "\n  "),
      "\nRun step1.1_compute_bi95_vocc.R for all required scenarios first."
    )
  )
}

finite_values <- function(r) {
  z <- values(r, mat = FALSE)
  z[is.finite(z)]
}

read_trend <- function(scenario, filename, template = NULL) {
  r <- rast(filename)

  if (!is.null(template) &&
      !compareGeom(r, template, stopOnError = FALSE)) {
    stop(
      paste0(
        "Trend-grid geometry differs between ", reference_scenario,
        " and ", scenario,
        ". Re-run step1.1 using identical projection and grid settings."
      )
    )
  }

  names(r) <- paste0("trend_", scenario)
  r
}

full_trend <- read_trend(reference_scenario, reference_trend_file)

counterfactual_trends <- setNames(
  Map(
    function(scenario, filename) {
      read_trend(scenario, filename, template = full_trend)
    },
    drivers$scenario,
    drivers$trend_file
  ),
  drivers$scenario
)

# Use the intersection of all seven trend rasters.
common_valid <- !is.na(full_trend)
for (s in drivers$scenario) {
  common_valid <- common_valid & !is.na(counterfactual_trends[[s]])
}

n_full <- global(!is.na(full_trend), "sum", na.rm = TRUE)[1, 1]
n_common <- global(common_valid, "sum", na.rm = TRUE)[1, 1]

cat(sprintf(
  "Common valid cells: %d of %d Full cells (%.1f%%)\n",
  n_common,
  n_full,
  100 * n_common / n_full
))

# Calculate contributions
summary_rows <- vector("list", nrow(drivers))

for (i in seq_len(nrow(drivers))) {
  scenario <- drivers$scenario[i]
  code <- drivers$code[i]

  contribution <- ifel(
    common_valid,
    full_trend - counterfactual_trends[[scenario]],
    NA
  )
  names(contribution) <- paste0("BI95_trend_contribution_", code)

  writeRaster(
    contribution,
    drivers$contribution_file[i],
    overwrite = TRUE
  )

  z <- finite_values(contribution)
  summary_rows[[i]] <- data.frame(
    scenario = scenario,
    driver = drivers$driver[i],
    code = code,
    n_cells = length(z),
    mean_BI_yr = mean(z),
    median_BI_yr = median(z),
    q05_BI_yr = as.numeric(quantile(z, 0.05)),
    q25_BI_yr = as.numeric(quantile(z, 0.25)),
    q75_BI_yr = as.numeric(quantile(z, 0.75)),
    q95_BI_yr = as.numeric(quantile(z, 0.95)),
    positive_cells_pct = 100 * mean(z > 0),
    negative_cells_pct = 100 * mean(z < 0),
    zero_cells_pct = 100 * mean(z == 0),
    stringsAsFactors = FALSE
  )
}

summary_df <- do.call(rbind, summary_rows)
write.csv(
  summary_df,
  summary_csv,
  row.names = FALSE
)
