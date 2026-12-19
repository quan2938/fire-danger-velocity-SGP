# BI95 trend and spatial gradient, 1980-2024 (Figure S1).

.config <- if (file.exists("code/00_config.R")) "code/00_config.R" else "../00_config.R"
if (!file.exists(.config)) stop("Open FireVelocity.Rproj before running this script.")
source(.config, local = TRUE, chdir = TRUE, encoding = "UTF-8")

library(terra)
if ("projNetwork" %in% getNamespaceExports("terra")) terra::projNetwork(FALSE)
library(sf)
library(ggplot2)
library(dplyr)
library(cowplot)
library(ggspatial)
library(scales)

vocc_dir <- file.path(velocity_dir, "dom")
shp_path <- boundary_file
out_dir  <- supp_dir
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

out_png <- file.path(out_dir, "FigureS1.png")
out_pdf <- file.path(out_dir, "FigureS1.pdf")

state_order <- c("Kansas", "Oklahoma", "Texas")
map_pad <- 50000

FIG_WIDTH_CM <- 30
FIG_HEIGHT_CM <- 13.5
FIG_DPI <- 600

BASE_FAMILY <- "sans"
BASE_SIZE <- 16
AXIS_TEXT_SIZE <- 11.5
LEGEND_TITLE_SIZE <- 11.5
LEGEND_TEXT_SIZE <- 10.8
PANEL_LABEL_SIZE <- 4.8
ANNOTATION_SIZE <- 4.0
BORDER_WIDTH <- 0.5
GRID_WIDTH <- 0.25
BOUNDARY_WIDTH <- 0.55

if (.Platform$OS.type == "windows") {
  windowsFonts(sans = windowsFont("Arial"))
}

nice_symmetric_limit <- function(x, probability = 0.98) {
  raw_limit <- as.numeric(
    quantile(abs(x), probs = probability, na.rm = TRUE, names = FALSE)
  )
  if (!is.finite(raw_limit) || raw_limit <= 0) return(0.01)
  max(abs(pretty(c(-raw_limit, raw_limit), n = 6)))
}

finite_values <- function(r) {
  z <- values(r, mat = FALSE)
  z[is.finite(z)]
}

make_map_df <- function(r, value_name) {
  df <- as.data.frame(r, xy = TRUE, na.rm = TRUE)
  names(df)[3] <- value_name
  df
}

theme_map <- theme_minimal(base_size = BASE_SIZE, base_family = BASE_FAMILY) +
  theme(
    text = element_text(family = BASE_FAMILY),
    axis.text = element_text(size = AXIS_TEXT_SIZE, color = "black"),
    axis.title = element_blank(),
    panel.grid.major = element_line(color = "grey88", linewidth = GRID_WIDTH),
    panel.grid.minor = element_blank(),
    panel.border = element_rect(color = "black", fill = NA, linewidth = BORDER_WIDTH),
    plot.margin = margin(5, 5, 5, 5),
    legend.title = element_text(size = LEGEND_TITLE_SIZE, face = "bold"),
    legend.text = element_text(size = LEGEND_TEXT_SIZE)
  )

# Study-area boundary
eco_shp <- st_read(shp_path, quiet = TRUE) |>
  st_make_valid() |>
  st_transform(5070)

if ("STATE_NAME" %in% names(eco_shp)) {
  idx <- match(state_order, eco_shp$STATE_NAME)
  eco_shp <- eco_shp[idx[!is.na(idx)], ]
}

# Step 1.1 outputs in EPSG:5070 (BI/year and BI/km)
inputs <- file.path(vocc_dir, c("VoCC_P95_Trend.tif", "VoCC_P95_Gradient.tif"))
missing_inputs <- inputs[!file.exists(inputs)]
if (length(missing_inputs)) {
  stop("Run step1.1 for dom first. Missing: ", paste(missing_inputs, collapse = ", "))
}
trend_r <- rast(inputs[1])
grad_r <- rast(inputs[2])
if (nlyr(trend_r) != 1 || nlyr(grad_r) != 1 ||
    !compareGeom(trend_r, grad_r, stopOnError = FALSE) ||
    !isTRUE(st_crs(crs(trend_r)) == st_crs(5070))) {
  stop("Expected matching single-layer EPSG:5070 rasters from step1.1.")
}
if (!length(finite_values(trend_r)) || !length(finite_values(grad_r))) {
  stop("Step 1.1 trend or gradient raster has no finite values.")
}

# Keep the native Albers grid. Only the graticule uses longitude and latitude.
bbox_plot <- st_bbox(eco_shp)
x_pad_plot <- as.numeric((bbox_plot["xmax"] - bbox_plot["xmin"]) * 0.02)
y_pad_plot <- as.numeric((bbox_plot["ymax"] - bbox_plot["ymin"]) * 0.02)
xlim_map <- c(bbox_plot["xmin"] - x_pad_plot, bbox_plot["xmax"] + x_pad_plot)
# Leave room above the northern boundary for the panel titles.
ylim_map <- c(bbox_plot["ymin"] - y_pad_plot, bbox_plot["ymax"] + 3 * y_pad_plot)

# Shared map data
trend_df <- make_map_df(trend_r, "trend")
grad_df <- make_map_df(grad_r, "gradient")

trend_max <- nice_symmetric_limit(finite_values(trend_r), probability = 0.98)
trend_min <- -trend_max
trend_breaks <- pretty(c(trend_min, trend_max), n = 5)
grad_max <- as.numeric(
  quantile(finite_values(grad_r), probs = 0.98, na.rm = TRUE, names = FALSE)
)
if (!is.finite(grad_max) || grad_max <= 0) grad_max <- max(finite_values(grad_r), na.rm = TRUE)
grad_max <- 2
grad_breaks <- seq(0, grad_max, by = 0.5)

trend_palette <- c(
  "#2166AC", "#67A9CF", "#D1E5F0", "#FFFFFF",
  "#FFFFD4", "#FEE391", "#FEC44F", "#FE9929",
  "#EC7014", "#CC4C02", "#8C2D04"
)
trend_palette_positions <- scales::rescale(
  c(
    -trend_max,
    -0.66 * trend_max,
    -0.33 * trend_max,
    0,
    0.10 * trend_max,
    0.25 * trend_max,
    0.40 * trend_max,
    0.55 * trend_max,
    0.70 * trend_max,
    0.85 * trend_max,
    trend_max
  ),
  from = c(-trend_max, trend_max)
)

warm_colors <- c("#ffffd4", "#fee391", "#fec44f", "#fe9929",
                 "#ec7014", "#cc4c02", "#8c2d04")

coord_sgp <- coord_sf(
  crs = st_crs(5070),
  default_crs = st_crs(5070),
  datum = st_crs(4326),
  xlim = xlim_map,
  ylim = ylim_map,
  expand = FALSE
)

base_map_layers <- list(
  geom_sf(data = eco_shp, fill = NA, color = "black", linewidth = BOUNDARY_WIDTH),
  scale_x_continuous(
    breaks = seq(-106, -94, by = 4),
    labels = function(x) sprintf("%.0f\u00b0W", abs(x))
  ),
  scale_y_continuous(
    breaks = seq(26, 40, by = 2),
    labels = function(y) sprintf("%.0f\u00b0N", y)
  ),
  coord_sgp,
  labs(x = NULL, y = NULL),
  annotation_scale(
    location = "bl",
    pad_x = unit(0.35, "cm"),
    pad_y = unit(0.30, "cm"),
    text_cex = 0.70
  ),
  annotation_north_arrow(
    location = "tr",
    pad_x = unit(0.25, "cm"),
    pad_y = unit(0.25, "cm"),
    style = north_arrow_fancy_orienteering(text_size = 7),
    height = unit(0.95, "cm"),
    width = unit(0.80, "cm")
  ),
  theme_map
)

# Panel a: BI95 trend
p_trend <- ggplot() +
  geom_tile(data = trend_df, aes(x = x, y = y, fill = trend, colour = after_scale(fill)),
            linewidth = 0.3) +
  scale_fill_gradientn(
    colors = trend_palette,
    values = trend_palette_positions,
    limits = c(trend_min, trend_max),
    oob = squish,
    breaks = trend_breaks,
    name = expression(atop("BI"["95"] * " trend", "(BI " * yr^{-1} * ")")),
    guide = guide_colorbar(
      title.position = "top",
      title.hjust = 0.5,
      barheight = unit(5.6, "cm"),
      barwidth = unit(0.45, "cm")
    )
  ) +
  annotate(
    "text", x = -Inf, y = Inf, label = "a  Temporal trend",
    hjust = -0.06, vjust = 1.25, size = PANEL_LABEL_SIZE,
    fontface = "bold", family = BASE_FAMILY
  ) +
  base_map_layers +
  theme(
    legend.position = "right",
    legend.margin = margin(0, 0, 0, 4)
  )

# Panel b: spatial gradient
p_grad <- ggplot() +
  geom_tile(data = grad_df, aes(x = x, y = y, fill = gradient, colour = after_scale(fill)),
            linewidth = 0.3) +
  scale_fill_gradientn(
    colors = warm_colors,
    limits = c(0, grad_max),
    oob = squish,
    breaks = grad_breaks,
    name = expression(atop("BI"["95"] * " gradient", "(BI " * km^{-1} * ")")),
    guide = guide_colorbar(
      title.position = "top",
      title.hjust = 0.5,
      barheight = unit(5.6, "cm"),
      barwidth = unit(0.45, "cm")
    )
  ) +
  annotate(
    "text", x = -Inf, y = Inf, label = "b  Spatial gradient",
    hjust = -0.06, vjust = 1.25, size = PANEL_LABEL_SIZE,
    fontface = "bold", family = BASE_FAMILY
  ) +
  base_map_layers +
  theme(
    legend.position = "right",
    legend.margin = margin(0, 0, 0, 4)
  )

final_fig <- plot_grid(
  p_trend,
  p_grad,
  ncol = 2,
  align = "hv",
  axis = "tblr",
  rel_widths = c(1, 1)
)

ggsave(
  out_png,
  final_fig,
  width = FIG_WIDTH_CM,
  height = FIG_HEIGHT_CM,
  units = "cm",
  dpi = FIG_DPI,
  bg = "white"
)

pdf_device <- if (capabilities("cairo")) grDevices::cairo_pdf else grDevices::pdf
ggsave(
  out_pdf,
  final_fig,
  width = FIG_WIDTH_CM,
  height = FIG_HEIGHT_CM,
  units = "cm",
  device = pdf_device,
  bg = "white"
)

cat("\nSaved:\n")
cat("  ", out_png, "\n", sep = "")
cat("  ", out_pdf, "\n", sep = "")
