# Figure 2. MTBS wildfire occurrence in the Southern Great Plains, 1984-2024.

.config <- if (file.exists("code/00_config.R")) "code/00_config.R" else "../00_config.R"
if (!file.exists(.config)) stop("Open FireVelocity.Rproj before running this script.")
source(.config, local = TRUE, chdir = TRUE, encoding = "UTF-8")

library(sf)
library(dplyr)
library(tidyr)
library(ggplot2)
library(lubridate)
library(scales)
library(cowplot)

sgp_path <- boundary_file
fire_path <- mtbs_file
BAND_DEG  <- 1.0

FIG_WIDTH_MM  <- 180
FIG_HEIGHT_MM <- 100
FIG_DPI       <- 600

BASE_FAMILY <- "sans"
BASE_SIZE   <- 7.5
AXIS_TEXT_SIZE  <- 7
AXIS_TITLE_SIZE <- 8
LEGEND_TEXT_SIZE <- 6.7
LEGEND_TITLE_SIZE <- 7.2
PANEL_LABEL_SIZE <- 2.9
ANNOTATION_SIZE <- 2.4
BORDER_WIDTH <- 0.5
GRID_WIDTH   <- 0.12
MAP_BOUNDARY_WIDTH <- 0.32
DATA_LINE_WIDTH <- 0.35

if (.Platform$OS.type == "windows") {
  windowsFonts(sans = windowsFont("Arial"))
}

period_levels <- c("1984-1989","1990-1999","2000-2009","2010-2019","2020-2024")
period_cols <- c(
  "1984-1989" = "#C9C9C9",
  "1990-1999" = "#7A7A7A",
  "2000-2009" = "#8EC6E8",
  "2010-2019" = "#E84A3C",
  "2020-2024" = "#9E1F1F"
)
# Omit marginal bands with little land in the study area from panels b and c.
EXCLUDE_LONS  <- c(-106.5, -94.5, -93.5)
state_levels <- c("Kansas","Oklahoma","Texas")
state_cols   <- c(
  "Kansas"   = "#2166ac",
  "Oklahoma" = "#1a9641",
  "Texas"    = "#b2182b"
)

for (path in c(sgp_path, fire_path)) {
  if (!file.exists(path)) stop("Missing shapefile: ", path)
}

# Study boundary and MTBS ignition points

sgp <- st_read(sgp_path, quiet = TRUE) |>
  st_make_valid() |>
  mutate(STATE_NAME = factor(STATE_NAME, levels = state_levels))
sgp_geog       <- st_transform(sgp, 4269)
sgp_5070       <- st_transform(sgp, 5070)
sgp_union_geog <- st_union(sgp_geog)
sgp_union_5070 <- st_union(sgp_5070)

fires_raw <- st_read(fire_path, quiet = TRUE) |>
  st_make_valid() |>
  mutate(
    Year = year(as.Date(ig_date)),
  ) |>
  filter(!is.na(Year), Year >= 1984, Year <= 2024) |>
  mutate(
    Period_Label = factor(case_when(
      Year <= 1989 ~ "1984-1989",
      Year <= 1999 ~ "1990-1999",
      Year <= 2009 ~ "2000-2009",
      Year <= 2019 ~ "2010-2019",
      TRUE         ~ "2020-2024"
    ), levels = period_levels)
  )

# Define longitude bands in NAD83.

bbox_sgp    <- st_bbox(sgp_union_geog)
lon_breaks  <- seq(floor(bbox_sgp["xmin"]), ceiling(bbox_sgp["xmax"]), by = BAND_DEG)
lon_centers <- (lon_breaks[-length(lon_breaks)] + lon_breaks[-1]) / 2
n_bands     <- length(lon_centers)
lat_min     <- bbox_sgp["ymin"] - 1
lat_max     <- bbox_sgp["ymax"] + 1

strips_sf <- do.call(rbind, lapply(seq_len(n_bands), function(i) {
  poly <- st_polygon(list(matrix(c(
    lon_breaks[i],   lat_min,
    lon_breaks[i+1], lat_min,
    lon_breaks[i+1], lat_max,
    lon_breaks[i],   lat_max,
    lon_breaks[i],   lat_min
  ), ncol = 2, byrow = TRUE)))
  st_sf(lon_center = lon_centers[i], band_id = i,
        geometry = st_sfc(poly, crs = 4269))
}))

# Measure the area of each clipped band in CONUS Albers (EPSG:5070).

land_df <- suppressWarnings(st_intersection(strips_sf, sgp_union_geog)) |>
  st_transform(5070) |>
  mutate(land_km2 = as.numeric(st_area(geometry)) / 1e6) |>
  st_drop_geometry() |>
  group_by(lon_center, band_id) |>
  summarise(land_km2 = sum(land_km2), .groups = "drop")

fires_centroid <- fires_raw |>
  st_transform(4269)

# Restrict the map to points inside the study boundary.
in_sgp    <- as.vector(st_within(fires_centroid, sgp_union_geog, sparse = FALSE))
fires_map <- fires_raw[in_sgp, ]
cat(sprintf("MTBS fires inside the study area: %d of %d\n", sum(in_sgp), nrow(fires_raw)))

fires_band <- suppressWarnings(
  st_join(fires_centroid[, c("Year", "geometry")],
          strips_sf,
          join = st_within)
) |>
  st_drop_geometry() |>
  filter(!is.na(lon_center))

fire_count <- fires_band |>
  group_by(lon_center, Year) |>
  summarise(n_fires = n(), .groups = "drop")

# Include years with no fires. Density is the number of fires per 1,000 km^2.

all_combos <- expand.grid(
  lon_center = lon_centers,
  Year       = 1984:2024,
  stringsAsFactors = FALSE
)

fire_annual <- all_combos |>
  left_join(fire_count, by = c("lon_center", "Year")) |>
  replace_na(list(n_fires = 0L)) |>
  left_join(land_df[, c("lon_center", "land_km2")], by = "lon_center") |>
  mutate(fire_density = n_fires / land_km2 * 1000)

# Fit annual fire density against year and report slopes per decade.

slope_df <- fire_annual |>
  group_by(lon_center) |>
  summarise({
    fit  <- lm(fire_density ~ Year)
    coef_sum <- summary(fit)$coefficients
    tibble(
      slope  = coef_sum[2, 1],
      se     = coef_sum[2, 2],
      t_val  = coef_sum[2, 3],
      p_val  = coef_sum[2, 4],
      r2     = summary(fit)$r.squared
    )
  }, .groups = "drop") |>
  mutate(
    ci95      = 1.96 * se,
    slope_dec = slope * 10,
    ci95_dec  = ci95  * 10,
    sig       = case_when(
      p_val < 0.001 ~ "***",
      p_val < 0.01  ~ "**",
      p_val < 0.05  ~ "*",
      TRUE          ~ "ns"
    ),
    sig_05    = p_val < 0.05,
    direction = ifelse(slope > 0, "Increase", "Decrease"),
    fill_cat  = paste0(direction, ifelse(sig_05, " (p\u202f<\u202f0.05)", " (p\u202f\u2265\u202f0.05)"))
  )

total_fires_df <- fire_annual |>
  group_by(lon_center) |>
  summarise(total_fires = sum(n_fires), .groups = "drop")
slope_df <- slope_df |> left_join(total_fires_df, by = "lon_center")

# Figure 2b. Trends by longitude band

fill_vals <- c(
  "Increase (p\u202f<\u202f0.05)"  = "#d73027",
  "Increase (p\u202f\u2265\u202f0.05)" = "#fc9272",
  "Decrease (p\u202f<\u202f0.05)"  = "#2166ac",
  "Decrease (p\u202f\u2265\u202f0.05)" = "#92c5de"
)

slope_plot_df <- slope_df |>
  filter(!lon_center %in% EXCLUDE_LONS) |>
  mutate(
    label_y = ifelse(slope_dec >= 0,
                     slope_dec + ci95_dec,
                     slope_dec - ci95_dec)
  )


panel_b <- ggplot(slope_plot_df, aes(x = lon_center, y = slope_dec, fill = fill_cat)) +
  geom_col(width = 0.98, alpha = 0.90) +
  geom_errorbar(
    aes(ymin = slope_dec - ci95_dec,
        ymax = slope_dec + ci95_dec),
    width = 0.22, linewidth = DATA_LINE_WIDTH, color = "grey25"
  ) +
  geom_hline(yintercept = 0, linewidth = DATA_LINE_WIDTH, color = "grey20") +
  geom_vline(xintercept = -100, color = "steelblue",
             linewidth = DATA_LINE_WIDTH, linetype = "dashed") +
  annotate("text", x = -100, y = Inf,
           label = "100\u00b0W", color = "steelblue",
           size = ANNOTATION_SIZE, hjust = -0.15, vjust = 1.5, fontface = "italic") +
  annotate("text", x = -Inf, y = Inf, label = "b",
           hjust = -0.3, vjust = 1.4, fontface = "bold",
           size = PANEL_LABEL_SIZE, color = "black") +
  geom_text(
    aes(y = label_y, label = total_fires,
        vjust = ifelse(slope_dec >= 0, -0.5, 1.5)),
    size = ANNOTATION_SIZE, color = "grey40"
  ) +
  scale_fill_manual(
    values = fill_vals,
    name   = NULL,
    labels = c(
      "Decrease (p\u202f<\u202f0.05)"  = "Decrease p < 0.05",
      "Decrease (p\u202f\u2265\u202f0.05)" = "Decrease ns",
      "Increase (p\u202f<\u202f0.05)"  = "Increase p < 0.05",
      "Increase (p\u202f\u2265\u202f0.05)" = "Increase ns"
    ),
    guide  = guide_legend(nrow = 1, byrow = TRUE,
                          keywidth = unit(0.35, "cm"),
                          keyheight = unit(0.25, "cm"))
  ) +
  scale_x_continuous(
    breaks = slope_plot_df$lon_center,
    labels = sprintf("%.1f\u00b0W", abs(slope_plot_df$lon_center))
  ) +
  scale_y_continuous(
    labels = function(x) sprintf("%+.2f", x),
    expand = expansion(mult = c(0.15, 0.15))
  ) +
  labs(
    x = NULL,
    y = "Density slope\n(fires / 1,000 km\u00b2 / decade)"
  ) +
  theme_minimal(base_size = BASE_SIZE, base_family = BASE_FAMILY) +
  theme(
    text              = element_text(family = BASE_FAMILY),
    axis.text.x       = element_text(size = AXIS_TEXT_SIZE, color = "black",
                                     angle = 35, hjust = 1),
    axis.text.y       = element_text(size = AXIS_TEXT_SIZE, color = "black"),
    axis.title        = element_text(size = AXIS_TITLE_SIZE, color = "black"),
    legend.position   = "bottom",
    legend.box.spacing = unit(4, "pt"),
    legend.text       = element_text(size = LEGEND_TEXT_SIZE - 0.5),
    legend.key.size   = unit(0.28, "cm"),
    legend.margin     = margin(0, 0, 0, 0),
    panel.grid.major.x = element_blank(),
    panel.grid.minor   = element_blank(),
    panel.border      = element_rect(color = "black", fill = NA, linewidth = BORDER_WIDTH),
    panel.grid.major.y = element_line(color = "grey90", linewidth = GRID_WIDTH),
    plot.margin       = margin(4, 4, 7, 6)
  )

fire_plot_df <- fire_annual |> filter(!lon_center %in% EXCLUDE_LONS)
cap_val      <- quantile(fire_plot_df$fire_density[fire_plot_df$fire_density > 0],
                         0.97, na.rm = TRUE)

# Figure 2c. Annual fire density
panel_c <- ggplot(fire_plot_df,
                  aes(x = Year, y = factor(lon_center), fill = fire_density)) +
  geom_tile(color = "white", linewidth = 0.15) +
  scale_fill_gradientn(
    colors   = c("#ffffd4","#fee391","#fec44f","#fe9929",
                 "#ec7014","#cc4c02","#8c2d04"),
    limits   = c(0, cap_val),
    oob      = squish,
    na.value = "grey92",
    name     = "Fires per 1,000 km\u00b2",
    guide    = guide_colorbar(
      barwidth = 4.0, barheight = 0.35,
      title.position = "left", title.hjust = 0.5,
      direction = "horizontal"
    )
  ) +
  # Mark bands with significant trends.
  geom_text(
    data = slope_plot_df |> filter(sig_05),
    aes(x = 2025.5,
        y = factor(lon_center),
        label = ifelse(slope > 0, "\u25b2", "\u25bc"),
        color = direction),
    size = ANNOTATION_SIZE, hjust = 0, inherit.aes = FALSE
  ) +
  scale_color_manual(
    values = c("Increase" = "#d73027", "Decrease" = "#2166ac"),
    guide  = "none"
  ) +
  scale_x_continuous(
    breaks = seq(1984, 2024, by = 5),
    expand = expansion(mult = c(0.01, 0.05))
  ) +
  scale_y_discrete(
    labels = function(x) sprintf("%.1f\u00b0W", abs(as.numeric(x)))
  ) +
  annotate("text", x = -Inf, y = Inf, label = "c",
           hjust = -0.3, vjust = 1.4, fontface = "bold",
           size = PANEL_LABEL_SIZE, color = "black") +
  labs(
    x = NULL,
    y = "Longitude band"
  ) +
  theme_minimal(base_size = BASE_SIZE, base_family = BASE_FAMILY) +
  theme(
    text              = element_text(family = BASE_FAMILY),
    axis.text.x       = element_text(size = AXIS_TEXT_SIZE, color = "black"),
    axis.text.y       = element_text(size = AXIS_TEXT_SIZE, color = "black"),
    axis.title        = element_text(size = AXIS_TITLE_SIZE, color = "black"),
    panel.grid        = element_blank(),
    panel.border      = element_rect(color = "black", fill = NA, linewidth = BORDER_WIDTH),
    legend.position   = c(0.74, 0.08),
    legend.justification = c(0.5, 0),
    legend.background = element_blank(),
    legend.box.margin = margin(0, 0, 0, 0),
    legend.title      = element_text(size = LEGEND_TITLE_SIZE, vjust = 0.8),
    legend.text       = element_text(size = LEGEND_TEXT_SIZE),
    plot.margin       = margin(3, 4, 3, 4)
  )

panel_c_legend <- cowplot::get_legend(
  panel_c +
    theme(
      legend.position = "bottom",
      legend.justification = "center",
      legend.box.margin = margin(0, 0, 0, 0)
    )
)
panel_c <- panel_c + theme(legend.position = "none")

# Figure 2a. Ignition points by period

library(ggspatial)

bbox      <- st_bbox(sgp_5070)

fig_h_cm <- FIG_HEIGHT_MM / 10
fig_w_cm <- FIG_WIDTH_MM / 10
map_data_ar <- diff(c(bbox["xmin"] - 50000, bbox["xmax"] + 50000)) /
               diff(c(bbox["ymin"] - 50000, bbox["ymax"] + 50000))
map_h_adj <- 1.0
lw_left  <- fig_h_cm * map_data_ar * map_h_adj
lw_right <- fig_w_cm - lw_left

state_labels <- sgp_5070 |>
  mutate(
    cx = st_coordinates(st_centroid(geometry))[, 1],
    cy = st_coordinates(st_centroid(geometry))[, 2]
  ) |>
  st_drop_geometry()

panel_a <- ggplot() +
  geom_sf(data  = sgp_5070,
          fill = "grey97", color = "black", linewidth = MAP_BOUNDARY_WIDTH) +
  geom_sf(data  = st_transform(fires_map, 5070),
          aes(color = Period_Label),
          size = 0.32, alpha = 0.70, shape = 16) +
  scale_color_manual(
    values = period_cols, name = "Period",
    guide  = guide_legend(
      title.position = "top",
      override.aes   = list(alpha = 0.9, size = 1.4),
      keywidth       = unit(0.45, "cm"),
      keyheight      = unit(0.32, "cm")
    )
  ) +
  annotation_scale(location = "br", style = "bar",
                   pad_x = unit(0.2, "cm"), pad_y = unit(0.15, "cm"),
                   width_hint = 0.24, height = unit(0.11, "cm"),
                   line_width = 0.25, text_cex = 0.5) +
  annotation_north_arrow(location = "tr",
                         pad_x = unit(0.12, "cm"), pad_y = unit(0.3, "cm"),
                         style  = north_arrow_fancy_orienteering(text_size = 5),
                         height = unit(0.8, "cm"), width = unit(0.7, "cm")) +
  coord_sf(
    crs    = st_crs(5070),
    datum  = sf::st_crs(4269),
    xlim   = c(bbox["xmin"] - 50000, bbox["xmax"] + 50000),
    ylim   = c(bbox["ymin"] - 50000, bbox["ymax"] + 50000),
    expand = FALSE
  ) +
  annotate("text", x = -Inf, y = Inf, label = "a",
           hjust = -0.18, vjust = 1.25, fontface = "bold",
           size = PANEL_LABEL_SIZE, color = "black") +
  labs(
    x = NULL,
    y = NULL
  ) +
  theme_minimal(base_size = BASE_SIZE, base_family = BASE_FAMILY) +
  theme(
    text                  = element_text(family = BASE_FAMILY),
    legend.position       = c(0.02, 0.01),
    legend.justification  = c(0, 0),
    legend.background     = element_blank(),
    legend.title          = element_text(size = LEGEND_TITLE_SIZE, face = "bold"),
    legend.text           = element_text(size = LEGEND_TEXT_SIZE),
    legend.margin         = margin(2, 3, 2, 3),
    axis.text             = element_text(size = AXIS_TEXT_SIZE, color = "black"),
    panel.border          = element_rect(color = "black", fill = NA, linewidth = BORDER_WIDTH),
    panel.grid.major      = element_line(color = "grey88", linewidth = GRID_WIDTH),
    plot.margin           = margin(5, 4, 5, 5)
  )

# Figure 2 layout and export

PLOT_LEFT   <- 0.000
PLOT_RIGHT  <- 0.985
PLOT_BOTTOM <- 0.000
PLOT_TOP    <- 1.000
COL_GAP     <- 0.045
RIGHT_GAP   <- 0.085
RIGHT_TOP_ADJ <- 0.04
RIGHT_BOTTOM_ADJ <- 0.04
C_PANEL_UP_SHIFT <- 0.035

left_w  <- lw_left / fig_w_cm
right_x <- PLOT_LEFT + left_w + COL_GAP
right_w <- PLOT_RIGHT - right_x
plot_h  <- PLOT_TOP - PLOT_BOTTOM

b_h <- 0.475
c_y_base <- PLOT_BOTTOM + RIGHT_BOTTOM_ADJ
b_y <- PLOT_TOP - RIGHT_TOP_ADJ - b_h
c_h <- b_y - RIGHT_GAP - c_y_base
c_y <- c_y_base + C_PANEL_UP_SHIFT
c_legend_x <- right_x + right_w * 0.23
c_legend_y <- c_y - 0.050
c_legend_w <- right_w * 0.60
c_legend_h <- 0.045

final_fig <- ggdraw() +
  draw_plot(panel_a, x = PLOT_LEFT, y = PLOT_BOTTOM,
            width = left_w, height = plot_h) +
  draw_plot(panel_b, x = right_x, y = b_y,
            width = right_w, height = b_h) +
  draw_plot(panel_c, x = right_x, y = c_y,
            width = right_w, height = c_h) +
  draw_grob(panel_c_legend, x = c_legend_x, y = c_legend_y,
            width = c_legend_w, height = c_legend_h)

out_path_png <- file.path(main_dir, "Figure2.png")
out_path_pdf <- file.path(main_dir, "Figure2.pdf")

ggsave(out_path_png, final_fig,
       width = FIG_WIDTH_MM, height = FIG_HEIGHT_MM,
       units = "mm", dpi = FIG_DPI, bg = "white")

pdf_device <- if (capabilities("cairo")) grDevices::cairo_pdf else grDevices::pdf
ggsave(out_path_pdf, final_fig,
       width = FIG_WIDTH_MM, height = FIG_HEIGHT_MM,
       units = "mm", device = pdf_device, bg = "white")

cat("Saved:", out_path_png, out_path_pdf, sep = "\n")
