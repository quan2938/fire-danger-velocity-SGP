# Eastward BI95 velocity across seven scenarios and gradient sensitivity (Figure S5).

.config <- if (file.exists("code/00_config.R")) "code/00_config.R" else "../00_config.R"
if (!file.exists(.config)) stop("Open FireVelocity.Rproj before running this script.")
source(.config, local = TRUE, chdir = TRUE, encoding = "UTF-8")

library(terra)
if ("projNetwork" %in% getNamespaceExports("terra")) terra::projNetwork(FALSE)
library(ggplot2)
library(cowplot)

vocc_input_root <- velocity_dir
figure_output_dir <- attribution_dir

common_mask_path <- file.path(attribution_dir, "common_valid_mask.tif")
common_summary_path <- file.path(attribution_dir, "common_mask_scenario_summary.csv")

gradient_sensitivity_csv <- file.path(figure_output_dir, "supp_gradient_sensitivity.csv")
paired_comparison_png <- file.path(supp_dir, "FigureS5.png")
paired_comparison_pdf <- file.path(supp_dir, "FigureS5.pdf")

factual_scenario <- "dom"
velocity_cap <- 100

counterfactual_scenarios <- data.frame(
  scenario = c(
    "dom_detrendT",
    "dom_detrendM",
    "dom_detrendW",
    "dom_detrendP",
    "dom_detrendS",
    "dom_detrendAll"
  ),
  label = c(
    "Temperature trend removed",
    "Actual vapour pressure trend removed",
    "Wind trend removed",
    "Precipitation trend removed",
    "Solar radiation trend removed",
    "All driver trends removed"
  ),
  code = c("T", "M", "W", "P", "S", "All"),
  stringsAsFactors = FALSE
)

dir.create(figure_output_dir, recursive = TRUE, showWarnings = FALSE)

required_rasters <- c(
  Trend = "VoCC_P95_Trend.tif",
  Gradient = "VoCC_P95_Gradient.tif",
  OrigAngle = "VoCC_P95_OrigAngle.tif",
  Angle = "VoCC_P95_Angle.tif",
  Velocity = "VoCC_P95_Velocity.tif",
  EastwardVelocity = "VoCC_P95_EastwardVelocity.tif"
)

all_scenarios <- c(factual_scenario, counterfactual_scenarios$scenario)
required_files <- unlist(lapply(
  all_scenarios,
  function(s) file.path(
    vocc_input_root,
    s,
    unname(required_rasters)
  )
))
missing_files <- required_files[!file.exists(required_files)]

if (length(missing_files) > 0) {
  stop(
    paste0(
      "Missing required VoCC rasters:\n  ",
      paste(missing_files, collapse = "\n  "),
      "\nRun step1.1_compute_bi95_vocc.R for all scenarios first."
    )
  )
}

read_scenario <- function(scenario, template = NULL) {
  scenario_dir <- file.path(vocc_input_root, scenario)
  result <- lapply(
    required_rasters,
    function(filename) rast(file.path(scenario_dir, filename))
  )
  names(result) <- names(required_rasters)

  for (name in names(result)[-1]) {
    if (!compareGeom(
      result[[1]],
      result[[name]],
      stopOnError = FALSE
    )) {
      stop(
        "Raster geometry differs within scenario ",
        scenario,
        ": ",
        name
      )
    }
  }

  if (!is.null(template) &&
      !compareGeom(
        result$Trend,
        template,
        stopOnError = FALSE
      )) {
    stop(
      "Raster geometry differs between ",
      factual_scenario,
      " and ",
      scenario,
      "."
    )
  }

  lapply(result, function(r) values(r, mat = FALSE))
}

circular_difference_deg <- function(angle_a, angle_b) {
  abs((angle_a - angle_b + 180) %% 360 - 180)
}

# Scenario and fixed-gradient velocities
full_raster_template <- rast(
  file.path(vocc_input_root, factual_scenario, required_rasters[["Trend"]])
)
full <- read_scenario(factual_scenario)

scenario_data <- setNames(
  lapply(
    counterfactual_scenarios$scenario,
    read_scenario,
    template = full_raster_template
  ),
  counterfactual_scenarios$scenario
)

full_gradient <- full$Gradient

derived <- list()
common_valid <- (
  is.finite(full$Trend) &
  is.finite(full$Gradient) &
  is.finite(full$OrigAngle) &
  is.finite(full$Angle) &
  is.finite(full$Velocity) &
  is.finite(full$EastwardVelocity) &
  full$Gradient > 0
)

all_data <- c(setNames(list(full), factual_scenario), scenario_data)

for (scenario in names(all_data)) {
  d <- all_data[[scenario]]

  native_eastward <- d$EastwardVelocity

  # Hold the factual gradient fixed and vary the temporal trend.
  # Bearings are clockwise from north, so the eastward component uses sine.
  fixed_signed_speed <- d$Trend / full_gradient
  fixed_eastward <- (
    -fixed_signed_speed *
    sin(full$OrigAngle * pi / 180)
  )

  fixed_invalid <- (
    !is.finite(fixed_signed_speed) |
    abs(fixed_signed_speed) > velocity_cap |
    !is.finite(fixed_eastward)
  )
  fixed_eastward[fixed_invalid] <- NA_real_

  valid <- (
    is.finite(d$Trend) &
    is.finite(d$Gradient) &
    is.finite(d$OrigAngle) &
    is.finite(d$Angle) &
    is.finite(native_eastward) &
    is.finite(fixed_eastward)
  )
  common_valid <- common_valid & valid

  derived[[scenario]] <- list(
    native_eastward = native_eastward,
    fixed_eastward = fixed_eastward
  )
}

n_common <- sum(common_valid)
cat("Common valid cells:", n_common, "\n")

if (n_common == 0) {
  stop("No valid cells are shared by all scenarios.")
}

# Use 1 for shared cells and NA elsewhere.
common_mask_raster <- full_raster_template
values(common_mask_raster) <- ifelse(common_valid, 1, NA_real_)
names(common_mask_raster) <- "common_valid_mask"
writeRaster(
  common_mask_raster,
  common_mask_path,
  overwrite = TRUE
)
cat("Saved common analysis mask:", common_mask_path, "\n")

# Check the fixed-gradient calculation against the factual raster.
full_reconstruction_error <- max(
  abs(
    derived[[factual_scenario]]$native_eastward[common_valid] -
    derived[[factual_scenario]]$fixed_eastward[common_valid]
  ),
  na.rm = TRUE
)
if (full_reconstruction_error > 1e-3) {
  stop(
    sprintf(
      "Fixed-gradient vector reconstruction failed (max error %.6f).",
      full_reconstruction_error
    )
  )
}

full_mean_eastward <- mean(
  derived[[factual_scenario]]$native_eastward[common_valid]
)

# Compare all seven scenarios on the same cells.
common_summary <- do.call(
  rbind,
  lapply(all_scenarios, function(scenario) {
    data.frame(
      scenario = scenario,
      n_cells = n_common,
      mean_eastward_velocity_km_yr = mean(
        derived[[scenario]]$native_eastward[common_valid]
      ),
      stringsAsFactors = FALSE
    )
  })
)
write.csv(
  common_summary,
  common_summary_path,
  row.names = FALSE
)
cat("Saved common-mask scenario summary:", common_summary_path, "\n")

# Gradient sensitivity
table_rows <- lapply(seq_len(nrow(counterfactual_scenarios)), function(i) {
  scenario <- counterfactual_scenarios$scenario[i]
  d <- scenario_data[[scenario]]
  v <- derived[[scenario]]

  gradient_relative_change <- (
    abs(d$Gradient - full$Gradient) /
    abs(full$Gradient)
  )
  angle_change <- circular_difference_deg(
    d$OrigAngle,
    full$OrigAngle
  )

  native_mean_eastward <- mean(
    v$native_eastward[common_valid]
  )
  fixed_mean_eastward <- mean(
    v$fixed_eastward[common_valid]
  )
  total_effect <- full_mean_eastward - native_mean_eastward
  temporal_trend_effect <- full_mean_eastward - fixed_mean_eastward
  gradient_correction <- fixed_mean_eastward - native_mean_eastward

  data.frame(
    scenario = scenario,
    driver = counterfactual_scenarios$label[i],
    code = counterfactual_scenarios$code[i],
    n_cells = n_common,
    gradient_correlation = cor(
      full$Gradient[common_valid],
      d$Gradient[common_valid]
    ),
    median_gradient_change_pct = 100 * median(
      gradient_relative_change[common_valid],
      na.rm = TRUE
    ),
    p90_gradient_change_pct = 100 * quantile(
      gradient_relative_change[common_valid],
      probs = 0.90,
      na.rm = TRUE,
      names = FALSE
    ),
    median_direction_change_deg = median(
      angle_change[common_valid],
      na.rm = TRUE
    ),
    p90_direction_change_deg = quantile(
      angle_change[common_valid],
      probs = 0.90,
      na.rm = TRUE,
      names = FALSE
    ),
    full_mean_eastward_km_yr = full_mean_eastward,
    native_mean_eastward_km_yr = native_mean_eastward,
    fixed_gradient_mean_eastward_km_yr = fixed_mean_eastward,
    total_counterfactual_effect_km_yr = total_effect,
    temporal_trend_effect_km_yr = temporal_trend_effect,
    gradient_correction_km_yr = gradient_correction,
    gradient_correction_pct_total_effect = (
      if (abs(total_effect) > 1e-12) {
        100 * abs(gradient_correction / total_effect)
      } else {
        NA_real_
      }
    ),
    stringsAsFactors = FALSE
  )
})

table_sx <- do.call(rbind, table_rows)

# Total effect = temporal-trend effect + gradient correction.
decomposition_error <- with(
  table_sx,
  total_counterfactual_effect_km_yr -
    temporal_trend_effect_km_yr -
    gradient_correction_km_yr
)
if (max(abs(decomposition_error), na.rm = TRUE) > 1e-10) {
  stop("Velocity components do not sum to the total effect.")
}

write.csv(
  table_sx,
  gradient_sensitivity_csv,
  row.names = FALSE
)

driver_abbr_lookup <- c(
  T = "Ta",
  M = "e[a]",
  W = "WS",
  P = "P",
  S = "SR",
  All = "All"
)

# Figure S5
scenario_levels <- rev(driver_abbr_lookup[counterfactual_scenarios$code])

eastward_plot_data <- data.frame(
  scenario = rep(unname(driver_abbr_lookup[table_sx$code]), each = 2),
  method = rep(
    c("Scenario gradient", "Fixed factual gradient"),
    times = nrow(table_sx)
  ),
  value = as.vector(t(cbind(
    table_sx$native_mean_eastward_km_yr,
    table_sx$fixed_gradient_mean_eastward_km_yr
  ))),
  stringsAsFactors = FALSE
)

plot_data <- eastward_plot_data
plot_data$scenario <- factor(
  plot_data$scenario,
  levels = scenario_levels
)
plot_data$method <- factor(
  plot_data$method,
  levels = c(
    "Scenario gradient",
    "Fixed factual gradient"
  )
)

segment_data <- data.frame(
  scenario = unname(driver_abbr_lookup[table_sx$code]),
  native = table_sx$native_mean_eastward_km_yr,
  fixed = table_sx$fixed_gradient_mean_eastward_km_yr,
  correction = table_sx$gradient_correction_km_yr
)
segment_data$scenario <- factor(
  segment_data$scenario,
  levels = scenario_levels
)
segment_data <- transform(
  segment_data,
  mid = (native + fixed) / 2,
  diff_label = sprintf("\u0394=%.3f", correction)
)

paired_plot <- ggplot() +
  geom_vline(
    xintercept = full_mean_eastward,
    linewidth = 0.6,
    linetype = "dashed",
    color = "grey45"
  ) +
  geom_segment(
    data = segment_data,
    aes(
      x = native,
      xend = fixed,
      y = scenario,
      yend = scenario
    ),
    linewidth = 0.9,
    color = "grey60"
  ) +
  geom_point(
    data = plot_data,
    aes(
      x = value,
      y = scenario,
      shape = method,
      color = method
    ),
    size = 3.5,
    stroke = 1.0
  ) +
  geom_text(
    data = segment_data,
    aes(
      x = mid,
      y = scenario,
      label = diff_label
    ),
    nudge_y = 0.22,
    size = 3.8,
    color = "grey25"
  ) +
  scale_shape_manual(
    values = c(
      "Scenario gradient" = 16,
      "Fixed factual gradient" = 1
    )
  ) +
  scale_color_manual(
    values = c(
      "Scenario gradient" = "#2166AC",
      "Fixed factual gradient" = "#D95F02"
    )
  ) +
  labs(
    x = expression("Mean eastward BI"["95"] * " velocity (km " * yr^{-1} * ")"),
    y = NULL,
    shape = NULL,
    color = NULL
  ) +
  scale_x_continuous(
    expand = expansion(mult = c(0.12, 0.16))
  ) +
  scale_y_discrete(
    labels = parse(text = scenario_levels)
  ) +
  theme_classic(base_size = 12) +
  theme(
    axis.line = element_line(linewidth = 0.5, color = "black"),
    axis.text = element_text(color = "black"),
    axis.ticks.y = element_blank(),
    legend.position = "top",
    legend.direction = "horizontal",
    plot.margin = margin(8, 10, 8, 8)
  )

ggsave(
  paired_comparison_png,
  paired_plot,
  width = 23,
  height = 15,
  units = "cm",
  dpi = 600,
  bg = "white"
)

pdf_device <- if (capabilities("cairo")) {
  grDevices::cairo_pdf
} else {
  grDevices::pdf
}
ggsave(
  paired_comparison_pdf,
  paired_plot,
  width = 23,
  height = 15,
  units = "cm",
  device = pdf_device,
  bg = "white"
)

cat("  ", gradient_sensitivity_csv, "\n", sep = "")
cat("  ", paired_comparison_png, "\n", sep = "")
cat("  ", paired_comparison_pdf, "\n", sep = "")
cat(sprintf(
  "Factual mean eastward velocity: %.3f km/yr\n",
  full_mean_eastward
))
