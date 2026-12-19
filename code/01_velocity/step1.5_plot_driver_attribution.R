# Driver contributions to BI95 trends and eastward velocity (Figure 3).

.config <- if (file.exists("code/00_config.R")) "code/00_config.R" else "../00_config.R"
if (!file.exists(.config)) stop("Open FireVelocity.Rproj before running this script.")
source(.config, local = TRUE, chdir = TRUE, encoding = "UTF-8")

library(terra)
if ("projNetwork" %in% getNamespaceExports("terra")) terra::projNetwork(FALSE)
library(cowplot)
library(ggplot2)
library(dplyr)
library(sf)
library(scales)

trend_dir <- attribution_dir
gradient_sensitivity_csv <- file.path(attribution_dir, "supp_gradient_sensitivity.csv")
shp_path <- boundary_file

out_dir <- main_dir
figure_png <- file.path(main_dir, "Figure3.png")
figure_pdf <- file.path(main_dir, "Figure3.pdf")
summary_csv <- file.path(attribution_dir, "figure3.csv")

FIG_WIDTH_MM <- 180
FIG_HEIGHT_MM <- 125
FIG_DPI <- 600
BASE_FAMILY <- "sans"
BASE_SIZE <- 7.5
AXIS_TEXT_SIZE <- 7
AXIS_TITLE_SIZE <- 8
LEGEND_TEXT_SIZE <- 6.7
LEGEND_TITLE_SIZE <- 7.2
PANEL_LABEL_SIZE <- 2.9
ANNOTATION_SIZE <- 2.4
BORDER_WIDTH <- 0.5
GRID_WIDTH <- 0.12
MAP_BOUNDARY_WIDTH <- 0.32
DATA_LINE_WIDTH <- 0.45
PANEL_LETTER_HJUST <- -0.2
MAP_TITLE_HJUST <- -1.20
PANEL_LABEL_VJUST <- 1.2
MAP_TITLE_VJUST <- 1.48

if (.Platform$OS.type == "windows") {
  windowsFonts(sans = windowsFont("Arial"))
}

TOP_LEFT_COLUMN_WIDTH <- 0.105
DRIVER_LABEL_COLUMN_WIDTH <- 0.149
D_PANEL_LEFT_PAD <- 0.006
LEGEND_COLUMN_WIDTH <- 0.105
MAP_PANEL_GAP_WIDTH <- 0.060

trend_summary_csv <- file.path(trend_dir, "bi95_trend_contribution_summary.csv")
trend_raster_files <- file.path(
  trend_dir,
  sprintf("Contribution_BI95_Trend_%s.tif", c("T", "M", "W", "P", "S"))
)
names(trend_raster_files) <- c("T", "M", "W", "P", "S")

dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

required_files <- c(
  gradient_sensitivity_csv,
  trend_summary_csv,
  trend_raster_files,
  shp_path
)
missing_files <- required_files[!file.exists(required_files)]
if (length(missing_files) > 0) {
  stop(
    "Missing required inputs:\n  ",
    paste(missing_files, collapse = "\n  "),
    call. = FALSE
  )
}

driver_labels <- c(
  T = "Temperature",
  M = "Vapour pressure",
  W = "Wind speed",
  P = "Precipitation",
  S = "Solar radiation",
  All = "All drivers"
)

driver_colors <- c(
  T = "#D73027",
  M = "#1F78B4",
  W = "#1B9E77",
  P = "#7570B3",
  S = "#E6AB02",
  All = "#4D4D4D"
)

theme_map <- theme_minimal(base_size = BASE_SIZE, base_family = BASE_FAMILY) +
  theme(
    text = element_text(family = BASE_FAMILY),
    axis.text = element_text(size = AXIS_TEXT_SIZE, color = "black"),
    panel.grid.major = element_line(color = "grey90", linewidth = GRID_WIDTH),
    panel.grid.minor = element_blank(),
    panel.border = element_rect(color = "black", fill = NA, linewidth = BORDER_WIDTH),
    plot.margin = margin(2, 2, 2, 2)
  )

theme_summary <- theme_minimal(base_size = BASE_SIZE, base_family = BASE_FAMILY) +
  theme(
    text = element_text(family = BASE_FAMILY),
    axis.text = element_text(size = AXIS_TEXT_SIZE, color = "black"),
    axis.title = element_text(size = AXIS_TITLE_SIZE, color = "black"),
    panel.grid.major.y = element_blank(),
    panel.grid.major.x = element_line(color = "grey90", linewidth = GRID_WIDTH),
    panel.grid.minor = element_blank(),
    panel.border = element_rect(color = "black", fill = NA, linewidth = BORDER_WIDTH),
    axis.ticks.y = element_blank(),
    plot.margin = margin(2, 3, 2, 2)
  )

# Panels a-e: BI95-trend contribution maps
trend_rasters <- lapply(trend_raster_files, rast)
template_raster <- trend_rasters[[1]]

for (code in names(trend_rasters)[-1]) {
  if (!compareGeom(template_raster, trend_rasters[[code]], stopOnError = FALSE)) {
    stop("Trend-contribution raster geometry differs for driver: ", code)
  }
}

trend_summary <- read.csv(trend_summary_csv, stringsAsFactors = FALSE)
if (!all(c("T", "M", "W") %in% trend_summary$code)) {
  stop("The trend summary must contain T, M, and W.")
}

eco_shp <- st_read(shp_path, quiet = TRUE) |>
  st_make_valid() |>
  st_transform(crs(template_raster))

if ("STATE_NAME" %in% names(eco_shp)) {
  state_order <- c("Kansas", "Oklahoma", "Texas")
  idx <- match(state_order, eco_shp$STATE_NAME)
  eco_shp <- eco_shp[idx[!is.na(idx)], ]
}

map_bbox <- st_bbox(eco_shp)
map_x_pad <- as.numeric((map_bbox["xmax"] - map_bbox["xmin"]) * 0.02)
map_y_pad <- as.numeric((map_bbox["ymax"] - map_bbox["ymin"]) * 0.02)

pooled_trend_values <- unlist(lapply(trend_rasters, function(r) {
  z <- values(r, mat = FALSE)
  z[is.finite(z)]
}))
raw_color_limit <- as.numeric(
  quantile(abs(pooled_trend_values), probs = 0.98, na.rm = TRUE, names = FALSE)
)
color_limit <- max(abs(pretty(c(-raw_color_limit, raw_color_limit), n = 6)))

trend_palette <- c(
  "#2166AC", "#67A9CF", "#D1E5F0", "#FFFFFF",
  "#FFFFD4", "#FEE391", "#FEC44F", "#FE9929",
  "#EC7014", "#CC4C02", "#8C2D04"
)
trend_palette_positions <- scales::rescale(
  c(
    -color_limit,
    -0.66 * color_limit,
    -0.33 * color_limit,
    0,
    0.10 * color_limit,
    0.25 * color_limit,
    0.40 * color_limit,
    0.55 * color_limit,
    0.70 * color_limit,
    0.85 * color_limit,
    color_limit
  ),
  from = c(-color_limit, color_limit)
)

trend_fill_scale <- scale_fill_gradientn(
  colors = trend_palette,
  values = trend_palette_positions,
  limits = c(-color_limit, color_limit),
  oob = squish,
  breaks = c(-color_limit, -0.5 * color_limit, 0, 0.5 * color_limit, color_limit),
  name = expression(atop("BI"["95"] * " trend", "(" * yr^{-1} * ")")),
  guide = guide_colorbar(
    title.position = "top",
    title.hjust = 0.5,
    barheight = grid::unit(34, "mm"),
    barwidth = grid::unit(3.2, "mm")
  )
)

map_codes <- c("T", "M", "W", "P", "S")
map_letters <- c(T = "a", M = "b", W = "c", P = "d", S = "e")
map_labels <- c(
  T = "Ta",
  M = "e[a]",
  W = "WS",
  P = "P",
  S = "SR"
)

make_map <- function(code, show_legend = FALSE) {
  r <- trend_rasters[[code]]
  map_df <- as.data.frame(r, xy = TRUE, na.rm = TRUE)
  names(map_df)[3] <- "contribution"
  stat <- trend_summary[trend_summary$code == code, ]
  stat_label <- sprintf("Median = %+.3f", stat$median_BI_yr)
  map_xlim <- c(map_bbox["xmin"] - map_x_pad, map_bbox["xmax"] + map_x_pad)
  map_title_x <- as.numeric(map_xlim[1] + diff(map_xlim) * 0.06)

  ggplot() +
    geom_tile(
      data = map_df,
      aes(x = x, y = y, fill = contribution, colour = after_scale(fill)),
      linewidth = 0.3
    ) +
    trend_fill_scale +
    geom_sf(data = eco_shp, fill = NA, color = "black", linewidth = MAP_BOUNDARY_WIDTH) +
    annotate(
      "text",
      x = -Inf,
      y = Inf,
      label = map_letters[code],
      hjust = PANEL_LETTER_HJUST,
      vjust = PANEL_LABEL_VJUST,
      size = PANEL_LABEL_SIZE,
      fontface = "bold",
      family = BASE_FAMILY
    ) +
    annotate(
      "text",
      x = map_title_x,
      y = Inf,
      label = map_labels[code],
      hjust = 0,
      vjust = MAP_TITLE_VJUST,
      size = ANNOTATION_SIZE,
      fontface = "plain",
      family = BASE_FAMILY,
      parse = TRUE
    ) +
    annotate(
      "text",
      x = -Inf,
      y = -Inf,
      label = stat_label,
      hjust = -0.08,
      vjust = -1.0,
      size = ANNOTATION_SIZE,
      family = BASE_FAMILY
    ) +
    coord_sf(
      crs = st_crs(eco_shp),
      default_crs = st_crs(eco_shp),
      xlim = c(map_bbox["xmin"] - map_x_pad, map_bbox["xmax"] + map_x_pad),
      ylim = c(map_bbox["ymin"] - map_y_pad, map_bbox["ymax"] + map_y_pad),
      expand = FALSE
    ) +
    scale_x_continuous(
      breaks = seq(-106, -94, by = 4),
      labels = function(x) sprintf("%.0f\u00b0W", abs(x))
    ) +
    labs(x = NULL, y = NULL) +
    theme_map +
    theme(
      legend.position = if (show_legend) "right" else "none",
      legend.title = element_text(size = LEGEND_TITLE_SIZE, face = "bold"),
      legend.text = element_text(size = LEGEND_TEXT_SIZE),
      legend.key.height = grid::unit(3.2, "mm"),
      legend.margin = margin(0, 0, 0, 0)
    )
}

map_panels <- lapply(map_codes, make_map)
trend_legend <- get_legend(make_map("T", show_legend = TRUE))

# Panel f: driver contributions to mean eastward velocity
effect_df <- read.csv(
  gradient_sensitivity_csv,
  stringsAsFactors = FALSE,
  check.names = FALSE
)

effect_df <- effect_df |>
  mutate(
    driver = unname(driver_labels[code]),
    driver_abbr = dplyr::case_when(
      code == "T" ~ "Ta",
      code == "M" ~ "e[a]",
      code == "W" ~ "WS",
      code == "P" ~ "P",
      code == "S" ~ "SR",
      code == "All" ~ "All",
      TRUE ~ code
    ),
    counterfactual_velocity_km_yr = native_mean_eastward_km_yr,
    effect_km_yr = full_mean_eastward_km_yr - counterfactual_velocity_km_yr,
    effect_type = "Factual minus counterfactual velocity"
  ) |>
  mutate(
    driver_abbr = factor(
      driver_abbr,
      levels = rev(c("Ta", "e[a]", "WS", "P", "SR", "All"))
    ),
    effect_label = sprintf("%+.2f", effect_km_yr),
    label_x = effect_km_yr + 0.035,
    label_hjust = 0
  )

write.csv(effect_df, summary_csv, row.names = FALSE)

panel_f <- ggplot(effect_df, aes(x = effect_km_yr, y = driver_abbr, color = code)) +
  geom_vline(xintercept = 0, linetype = "dashed", linewidth = 0.32, color = "grey45") +
  geom_segment(aes(x = 0, xend = effect_km_yr, yend = driver_abbr), linewidth = DATA_LINE_WIDTH, alpha = 0.75) +
  geom_point(size = 1.75, stroke = 0.35) +
  geom_text(
    aes(x = label_x, label = effect_label, hjust = label_hjust),
    color = "black",
    size = ANNOTATION_SIZE,
    family = BASE_FAMILY
  ) +
  annotate(
    "text",
    x = -Inf,
    y = Inf,
    label = "f",
    hjust = PANEL_LETTER_HJUST,
    vjust = PANEL_LABEL_VJUST,
    size = PANEL_LABEL_SIZE,
    fontface = "bold",
    family = BASE_FAMILY
  ) +
  annotate(
    "text",
    x = -Inf,
    y = Inf,
    label = expression("Velocity contribution (km yr"^{-1}*")"),
    hjust = -0.07,
    vjust = 1.0,
    size = ANNOTATION_SIZE,
    fontface = "plain",
    family = BASE_FAMILY,
    parse = FALSE
  ) +
  scale_color_manual(values = driver_colors, guide = "none") +
  scale_x_continuous(
    breaks = c(-0.2, 0.2, 0.6, 1.0, 1.4),
    labels = c("-0.2", "0.2", "0.6", "1.0", "1.4"),
    limits = c(-0.24, 1.46),
    expand = expansion(mult = c(0, 0))
  ) +
  labs(
    x = NULL,
    y = NULL
  ) +
  scale_y_discrete(
    labels = setNames(parse(text = levels(effect_df$driver_abbr)), levels(effect_df$driver_abbr)),
    expand = expansion(add = c(0.55, 0.65))
  ) +
  theme_summary +
  theme(
    axis.text.y = element_text(size = AXIS_TEXT_SIZE, color = "black"),
    axis.ticks.y = element_blank(),
    plot.margin = margin(2, 2, 2, 2)
  )

aligned_maps <- align_plots(plotlist = map_panels, align = "hv", axis = "tblr")

top_row <- plot_grid(
  aligned_maps[[1]],
  NULL,
  aligned_maps[[2]],
  NULL,
  aligned_maps[[3]],
  ncol = 5,
  align = "hv",
  axis = "tblr",
  rel_widths = c(1, MAP_PANEL_GAP_WIDTH, 1, MAP_PANEL_GAP_WIDTH, 1)
)

bottom_row <- plot_grid(
  aligned_maps[[4]],
  NULL,
  aligned_maps[[5]],
  NULL,
  panel_f,
  ncol = 5,
  align = "hv",
  axis = "tblr",
  rel_widths = c(1, MAP_PANEL_GAP_WIDTH, 1, MAP_PANEL_GAP_WIDTH, 1)
)

main_panels <- plot_grid(
  top_row,
  bottom_row,
  ncol = 1,
  rel_heights = c(1, 1),
  align = "v",
  axis = "lr"
)

legend_shifted <- ggdraw() +
  draw_grob(trend_legend, x = 0.00, y = 0, width = 1, height = 1)

figure3_compact <- plot_grid(
  main_panels,
  legend_shifted,
  ncol = 2,
  rel_widths = c(1, LEGEND_COLUMN_WIDTH),
  align = "h"
)

ggsave(
  figure_png,
  figure3_compact,
  width = FIG_WIDTH_MM,
  height = FIG_HEIGHT_MM,
  units = "mm",
  dpi = FIG_DPI,
  bg = "white"
)

pdf_device <- if (capabilities("cairo")) grDevices::cairo_pdf else grDevices::pdf
ggsave(
  figure_pdf,
  figure3_compact,
  width = FIG_WIDTH_MM,
  height = FIG_HEIGHT_MM,
  units = "mm",
  device = pdf_device,
  bg = "white"
)

cat("\nSaved Figure 3 and summary:\n")
cat("  ", figure_png, "\n", sep = "")
cat("  ", figure_pdf, "\n", sep = "")
cat("  ", summary_csv, "\n", sep = "")
