# BI95 velocity, annual means and isopleth shifts (Figures 1 and S2-S4).

.config <- if (file.exists("code/00_config.R")) "code/00_config.R" else "../00_config.R"
if (!file.exists(.config)) stop("Open FireVelocity.Rproj before running this script.")
source(.config, local = TRUE, chdir = TRUE, encoding = "UTF-8")

library(terra)
if ("projNetwork" %in% getNamespaceExports("terra")) terra::projNetwork(FALSE)
library(sf)
library(ggplot2)
library(dplyr)
library(tidyr)
library(cowplot)
library(ggspatial)
library(scales)
library(trend)

scenario_id <- "dom"

data_dir <- file.path(velocity_dir, "dom")
out_dir  <- main_dir

shp_path <- boundary_file
common_mask_path <- file.path(attribution_dir, "common_valid_mask.tif")

main_figure_path <- file.path(main_dir, "Figure1.png")
supp_bi_timeseries_path <- file.path(supp_dir, "FigureS2.png")
sens_isopleths_path <- file.path(supp_dir, "FigureS3.png")
sens_longitude_path <- file.path(supp_dir, "FigureS4.png")

target_bi <- 60
ARROW_SCALE <- 14

FIG_WIDTH_MM <- 180
FIG_HEIGHT_MM <- 100
FIG_DPI <- 600
SUPP_C_WIDTH_CM <- 20
SUPP_C_HEIGHT_CM <- 18
BASE_FAMILY <- "sans"
BASE_SIZE <- 7.5
AXIS_TEXT_SIZE <- 7
AXIS_TITLE_SIZE <- 8
LEGEND_TEXT_SIZE <- 6.7
LEGEND_TITLE_SIZE <- 7.2
PANEL_LABEL_SIZE <- 2.9
ANNOTATION_SIZE <- 2.4
BORDER_WIDTH <- 0.5
ROSE_BORDER_WIDTH <- 0.28
SUPP_BORDER_WIDTH <- 0.5
GRID_WIDTH <- 0.12
MAP_BOUNDARY_WIDTH <- 0.32
DATA_LINE_WIDTH <- 0.45

pdf_device <- if (capabilities("cairo")) {
  grDevices::cairo_pdf
} else {
  grDevices::pdf
}

pdf_path_from_png <- function(path) {
  if (grepl("\\.[Pp][Nn][Gg]$", path)) {
    sub("\\.[Pp][Nn][Gg]$", ".pdf", path)
  } else {
    paste0(path, ".pdf")
  }
}

save_png_pdf <- function(path, plot, width, height, units, dpi = FIG_DPI,
                         bg = "white") {
  ggsave(
    path,
    plot,
    width = width,
    height = height,
    units = units,
    dpi = dpi,
    bg = bg
  )
  pdf_path <- pdf_path_from_png(path)
  ggsave(
    pdf_path,
    plot,
    width = width,
    height = height,
    units = units,
    device = pdf_device,
    bg = bg
  )
  invisible(c(png = path, pdf = pdf_path))
}

if (.Platform$OS.type == "windows") {
  windowsFonts(sans = windowsFont("Arial"))
}

if (!grepl("^[A-Za-z0-9_-]+$", scenario_id))
  stop("Invalid scenario ID: ", scenario_id)

if (!dir.exists(data_dir)) {
  stop(
    sprintf(
      paste0(
        "Scenario directory not found: %s\n",
        "Run step 1.1 for the selected scenario."
      ),
      data_dir
    )
  )
}
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)

state_order <- c("Kansas", "Oklahoma", "Texas")

period_years <- list(
  "1980-1989" = 1980:1989,
  "1990-1999" = 1990:1999,
  "2000-2009" = 2000:2009,
  "2010-2019" = 2010:2019,
  "2020-2024" = 2020:2024
)
period_cols <- c(
  "1980-1989" = "#C9C9C9",
  "1990-1999" = "#8EC6E8",
  "2000-2009" = "#F28500",
  "2010-2019" = "#E84A3C",
  "2020-2024" = "#9E1F1F"
)

state_cols <- c(
  "Kansas"   = "#2166ac",
  "Oklahoma" = "#1a9641",
  "Texas"    = "#b2182b"
)

# Scenario inputs

required_files <- c(
  "ts_annual_p95.csv",
  "iso_lon_p95.csv",
  "arrows_vocc_p95.csv",
  "VoCC_P95_Velocity.tif",
  "VoCC_P95_Angle.tif",
  "VoCC_P95_EastwardVelocity.tif",
  "vocc_summary_p95.csv"
)
missing_files <- required_files[
  !file.exists(file.path(data_dir, required_files))
]
if (length(missing_files) > 0) {
  stop(
    sprintf(
      paste0(
        "Missing step 1.1 outputs for %s:\n  %s\n",
        "Check the scenario and rerun step 1.1."
      ),
      scenario_id,
      paste(missing_files, collapse = "\n  ")
    )
  )
}

if (!file.exists(common_mask_path)) {
  stop(
    paste0(
      "Missing common analysis mask: ",
      common_mask_path,
      "\nRun step1.2_decompose_eastward_velocity.R before this script."
    ),
    call. = FALSE
  )
}

info_path <- file.path(data_dir, "scenario_info.csv")
if (file.exists(info_path)) {
  scenario_info <- read.csv(info_path, stringsAsFactors = FALSE)
  if (nrow(scenario_info) > 0 &&
      !identical(as.character(scenario_info$scenario_id[1]), scenario_id)) {
    stop("Scenario ID mismatch in ", info_path)
  }
}

ts_df <- read.csv(file.path(data_dir, "ts_annual_p95.csv"))

iso_lon_df       <- read.csv(file.path(data_dir, "iso_lon_p95.csv"))
iso_ts_rangeland <- iso_lon_df |> filter(!is.na(iso_q75_lon))

gpkg_fn <- file.path(data_dir, sprintf("isopleths_p95_bi_%.0f.gpkg", target_bi))
if (!file.exists(gpkg_fn))
  stop(sprintf("Missing %s. Run step 1.1 first.", basename(gpkg_fn)))

all_contours <- st_read(gpkg_fn, quiet = TRUE)
df_vec       <- read.csv(file.path(data_dir, "arrows_vocc_p95.csv"))

all_contours$Period <- factor(all_contours$Period, levels = names(period_years))

# Convert km/year to m/year for the projected map.
df_vec$u_s <- df_vec$u * 1000 * ARROW_SCALE
df_vec$v_s <- df_vec$v * 1000 * ARROW_SCALE

eco_shp <- st_read(shp_path, quiet = TRUE) |>
  st_make_valid() |>
  st_transform(5070)
eco_shp          <- eco_shp[match(state_order, eco_shp$STATE_NAME), ]
eco_v            <- vect(eco_shp)
study_area_union <- st_union(eco_shp) |> st_make_valid()

df_vec_sf  <- st_as_sf(df_vec, coords = c("x", "y"), crs = 5070)
inside_idx <- as.vector(st_within(df_vec_sf, study_area_union, sparse = FALSE))
n_before   <- nrow(df_vec)
df_vec     <- df_vec[inside_idx, ]
cat(sprintf("Within study area: %d of %d arrows\n", nrow(df_vec), n_before))

# Omit the slowest 20% of arrows.
speed_vec <- sqrt(df_vec$u^2 + df_vec$v^2)
df_vec    <- df_vec[speed_vec >= quantile(speed_vec, 0.10, na.rm = TRUE), ]
cat(sprintf("After speed filtering: %d arrows\n", nrow(df_vec)))

r_velo  <- rast(file.path(data_dir, "VoCC_P95_Velocity.tif"))
r_angle <- rast(file.path(data_dir, "VoCC_P95_Angle.tif"))
r_east  <- rast(file.path(data_dir, "VoCC_P95_EastwardVelocity.tif"))
r_common <- rast(common_mask_path)

if (!compareGeom(r_east, r_common, stopOnError = FALSE)) {
  stop(
    "common_valid_mask.tif geometry differs from the selected scenario rasters."
  )
}

r_velo_mask  <- mask(crop(r_velo,  eco_v), eco_v)
r_angle_mask <- mask(crop(r_angle, eco_v), eco_v)
r_east_mask  <- mask(crop(r_east,  eco_v), eco_v)

df_velo           <- as.data.frame(r_velo_mask, xy = TRUE, na.rm = TRUE)
names(df_velo)[3] <- "VeloVal"
df_velo           <- df_velo[is.finite(df_velo$VeloVal), ]
df_velo$VeloVal   <- abs(df_velo$VeloVal)

# Panel a uses the full factual grid. Panel b uses the seven-scenario mask.
r_common_mask <- mask(crop(r_common, eco_v), eco_v)
r_angle_b <- mask(r_angle_mask, r_common_mask)
r_velo_b  <- mask(r_velo_mask,  r_common_mask)
r_east_b  <- mask(r_east_mask,  r_common_mask)

panel_b_values <- values(
  c(r_angle_b, r_velo_b, r_east_b),
  mat = TRUE
)
valid_b <- apply(panel_b_values, 1, function(z) all(is.finite(z)))
panel_b_values <- panel_b_values[valid_b, , drop = FALSE]

ang_all <- as.numeric(panel_b_values[, 1])
vel_all <- as.numeric(panel_b_values[, 2])
east_all <- as.numeric(panel_b_values[, 3])
mean_eastward_velocity <- mean(east_all, na.rm = TRUE)
cat(sprintf(
  "  Panel b common-mask cells: %d\n",
  length(east_all)
))

# Speed-weighted directional distribution and Rayleigh test
make_rose_panel <- function(angles_v, velos_v, plot_title = NULL,
                            base_size = BASE_SIZE) {

  wt <- abs(velos_v)

  breaks  <- seq(0, 360, by = 15)
  bin_ctr <- breaks[-length(breaks)] + 7.5
  wt_freq <- vapply(seq_along(bin_ctr), function(i) {
    idx <- angles_v >= breaks[i] & angles_v < breaks[i + 1]
    sum(wt[idx], na.rm = TRUE)
  }, numeric(1))
  df_rose <- data.frame(angle = bin_ctr, wfreq = wt_freq)

  rads      <- angles_v * pi / 180
  wt_sum    <- sum(wt)

  # Bearings include the trend sign. Use speed magnitude for both components.
  east_mean  <- mean(wt * sin(rads), na.rm = TRUE)
  north_mean <- mean(wt * cos(rads), na.rm = TRUE)

  resultant_speed <- sqrt(east_mean^2 + north_mean^2)
  dom_deg <- (atan2(east_mean, north_mean) * 180 / pi + 360) %% 360

  mean_speed <- mean(wt, na.rm = TRUE)

  # Directional concentration for the weighted Rayleigh test.
  Rx    <- sum(wt * cos(rads)) / wt_sum
  Ry    <- sum(wt * sin(rads)) / wt_sum
  R_bar <- sqrt(Rx^2 + Ry^2)
  dirs      <- c("N","NNE","NE","ENE","E","ESE","SE","SSE",
                 "S","SSW","SW","WSW","W","WNW","NW","NNW")
  dom_label <- dirs[round(dom_deg / 22.5) %% 16 + 1]
  n_eff  <- wt_sum^2 / sum(wt^2)
  z_stat <- n_eff * R_bar^2
  p_val  <- exp(-z_stat) *
    (1 + (2*z_stat - z_stat^2)/(4*n_eff) -
       (24*z_stat - 132*z_stat^2 + 76*z_stat^3 - 9*z_stat^4)/(288*n_eff^2))
  p_val <- max(min(p_val, 1), 1e-300)

  p_lab <- if (p_val < 0.01) "p < 0.01" else sprintf("p = %.2f", p_val)

  max_w     <- max(wt_freq)
  ring_step <- max(ceiling(max_w / 5 / 100) * 100, 100)
  ring_vals <- seq(ring_step, 5 * ring_step, by = ring_step)
  y_max     <- 5 * ring_step
  arrow_tip <- y_max * 0.80
  ann_sz    <- base_size * 0.34
  ring_sz   <- base_size * 0.14

  arrow_angle <- (90 - dom_deg) %% 360
  if (arrow_angle >  90) arrow_angle <- arrow_angle - 180
  if (arrow_angle < -90) arrow_angle <- arrow_angle + 180

  p <- ggplot(df_rose, aes(x = angle, y = wfreq))
  for (r in ring_vals)
    p <- p + geom_hline(yintercept = r, color = "grey88", linewidth = 0.28)

  p <- p +
    geom_bar(stat = "identity", width = 13,
             fill = "#d73027", color = "white",
             linewidth = 0.03, alpha = 0.88) +
    annotate("segment",
             x = dom_deg, xend = dom_deg, y = 0, yend = arrow_tip,
             arrow = arrow(length = unit(0.08, "cm"), type = "closed"),
             color = "black", linewidth = 0.55) +
    annotate("text",
             x = dom_deg - 14, y = arrow_tip * 0.60,
            label = sprintf("%.2f\u00B0", dom_deg),
             size = ann_sz * 0.95, hjust = 0, vjust = 2.6,
             angle = arrow_angle, color = "black", fontface = "bold") +
    annotate("text",
             x = dom_deg - 8, y = arrow_tip * 0.58,
            label = sprintf("bold('%.2f km ' * 'yr'^{-1})", east_mean),
             size = ann_sz, hjust = 0.5, vjust = -0.15,
             angle = arrow_angle, color = "black", parse = TRUE) +
    coord_polar(start = 0, direction = 1, clip = "off") +
    scale_x_continuous(breaks = seq(0, 315, by = 45),
                       labels = c("N","NE","E","SE","S","SW","W","NW")) +
    scale_y_continuous(limits = c(0, y_max), breaks = ring_vals) +
    labs(title = plot_title, x = NULL, y = NULL) +
    theme_minimal(base_size = base_size, base_family = BASE_FAMILY) +
    theme(
      plot.title   = element_text(face = "bold", hjust = 0.5,
                                  size = base_size + 0.5, margin = margin(b = 4)),
      text = element_text(family = BASE_FAMILY),
      axis.text.x  = element_text(size = AXIS_TEXT_SIZE, color = "grey20",
                                  margin = margin(t = 4)),
      axis.text.y  = element_blank(),
      axis.title.y = element_blank(),
      panel.grid   = element_blank(),
      panel.border = element_rect(color = "black", fill = NA, linewidth = ROSE_BORDER_WIDTH),
      plot.margin  = margin(0.5, 3, 2, 3)
    )
  return(list(
    plot = p,
    R_bar = R_bar,
    p_lab = p_lab,
    direction_deg = dom_deg,
    mean_speed = mean_speed,
    resultant_speed = resultant_speed,
    eastward_speed = east_mean,
    northward_speed = north_mean
  ))
}

# Figure 1a. Velocity and decadal isopleths

bbox_sgp <- st_bbox(eco_shp)
map_pad  <- 50000

fig_h_cm    <- FIG_HEIGHT_MM / 10
fig_w_cm    <- FIG_WIDTH_MM / 10
map_data_ar <- diff(c(bbox_sgp["xmin"] - map_pad, bbox_sgp["xmax"] + map_pad)) /
               diff(c(bbox_sgp["ymin"] - map_pad, bbox_sgp["ymax"] + map_pad))
lw_left  <- fig_h_cm * map_data_ar
lw_right <- fig_w_cm - lw_left

velo_colors <- c("#ffffd4","#fee391","#fec44f","#fe9929",
                 "#ec7014","#cc4c02","#8c2d04")
velo_breaks <- c(0, 5, 10, 15, 20, 30, 40)
velo_values <- scales::rescale(velo_breaks, from = c(0, 40))

pa_velo_x <- 0.165; pa_velo_y <- 0.055
pa_iso_x  <- 0.325; pa_iso_y  <- 0.065

pa_main <- ggplot() +
  geom_tile(data = df_velo, aes(x = x, y = y, fill = VeloVal)) +
  scale_fill_gradientn(
    colors   = velo_colors, values   = velo_values,
    limits   = c(0, 40),   oob      = squish,
    na.value = "grey92",   guide    = "none"
  ) +
  geom_sf(data = eco_shp, fill = NA, color = "black", linewidth = MAP_BOUNDARY_WIDTH) +
  geom_sf(data = all_contours |> filter(Period != "2020-2024"),
          aes(color = Period), linewidth = 0.42) +
  scale_color_manual(values = period_cols, guide = "none") +
  geom_segment(
    data = df_vec, aes(x = x, y = y, xend = x + u_s, yend = y + v_s),
    arrow = arrow(length = unit(0.10, "cm"), type = "open", ends = "last"),
    color = "grey15", alpha = 0.85, linewidth = 0.28
  ) +
  annotation_scale(location = "br", style = "bar",
                   pad_x = unit(0.2, "cm"), pad_y = unit(0.15, "cm"),
                   width_hint = 0.24, height = unit(0.11, "cm"),
                   line_width = 0.25, text_cex = 0.5) +
  annotation_north_arrow(location = "tr",
                         pad_x = unit(0.12, "cm"), pad_y = unit(0.3, "cm"),
                         style  = north_arrow_fancy_orienteering(text_size = 5),
                         height = unit(0.8, "cm"), width = unit(0.7, "cm")) +
  coord_sf(crs         = st_crs(5070),
           default_crs = st_crs(5070),
           xlim        = c(bbox_sgp["xmin"] - map_pad, bbox_sgp["xmax"] + map_pad),
           ylim        = c(bbox_sgp["ymin"] - map_pad, bbox_sgp["ymax"] + map_pad),
           expand      = FALSE) +
  annotate("text", x = -Inf, y = Inf, label = "a",
           hjust = -0.18, vjust = 1.25, fontface = "bold", size = PANEL_LABEL_SIZE) +
  labs(x = NULL, y = NULL) +
  theme_minimal(base_size = BASE_SIZE, base_family = BASE_FAMILY) +
  theme(
    text             = element_text(family = BASE_FAMILY),
    axis.text        = element_text(size = AXIS_TEXT_SIZE, color = "black"),
    panel.border     = element_rect(color = "black", fill = NA, linewidth = BORDER_WIDTH),
    panel.grid.major = element_line(color = "grey88", linewidth = GRID_WIDTH),
    plot.margin      = margin(5, 4, 5, 5)
  )

pa_velo_title_gap <- 0.028
pa_leg_velo_title_1 <- grid::textGrob(
  expression(bold("BI"["95"]*" velocity")),
  gp = grid::gpar(fontfamily = BASE_FAMILY, fontsize = LEGEND_TITLE_SIZE, fontface = "bold")
)
pa_leg_velo_title_2 <- grid::textGrob(
  expression(bold("(km yr"^{-1}*")")),
  gp = grid::gpar(fontfamily = BASE_FAMILY, fontsize = LEGEND_TITLE_SIZE, fontface = "bold")
)

pa_leg_velo <- cowplot::get_legend(
  ggplot(df_velo, aes(x = x, y = y, fill = VeloVal)) +
    geom_tile() +
    scale_fill_gradientn(
      colors  = velo_colors, values = velo_values,
      limits  = c(0, 40), oob = squish,
      name    = NULL,
      breaks  = c(0, 10, 20, 30, 40),
      guide   = guide_colorbar(barwidth = 0.45, barheight = 2.4)
    ) +
    theme(legend.background = element_blank(),
          text = element_text(family = BASE_FAMILY),
          legend.text  = element_text(size = LEGEND_TEXT_SIZE))
)

pa_leg_iso <- cowplot::get_legend(
  ggplot() +
    geom_sf(data = all_contours |> filter(Period != "2020-2024"),
            aes(color = Period)) +
    scale_color_manual(
      values = period_cols,
      name   = expression(bold("BI"["95"]*" isopleth")),
      guide  = guide_legend(keywidth = unit(0.45, "cm"), keyheight = unit(0.32, "cm"),
                            title.position = "top",
                            title.theme = element_text(margin = margin(b = 2)))
    ) +
    theme(legend.background    = element_blank(),
          text = element_text(family = BASE_FAMILY),
          legend.key           = element_blank(),
          legend.box.background = element_blank(),
          legend.title         = element_text(size = LEGEND_TITLE_SIZE, face = "bold"),
          legend.text          = element_text(size = LEGEND_TEXT_SIZE))
)

panel_a <- ggdraw(pa_main) +
  draw_grob(pa_leg_velo_title_1, x = pa_velo_x - 0.005, y = pa_velo_y + 0.220,
            width = 0.12, height = 0.025) +
  draw_grob(pa_leg_velo_title_2, x = pa_velo_x - 0.005, y = pa_velo_y + 0.220 - pa_velo_title_gap,
            width = 0.12, height = 0.025) +
  draw_grob(pa_leg_velo, x = pa_velo_x, y = pa_velo_y, width = 0.11, height = 0.23) +
  draw_grob(pa_leg_iso,  x = pa_iso_x,  y = pa_iso_y,  width = 0.23, height = 0.20)

# Figure 1b. Directional distribution

rose_res <- make_rose_panel(ang_all, vel_all, plot_title = NULL, base_size = BASE_SIZE)

# Check the eastward raster against the reconstructed component.
if (!isTRUE(all.equal(
  mean_eastward_velocity, rose_res$eastward_speed, tolerance = 1e-6
))) {
  stop(sprintf(
    paste0(
      "Mean eastward velocity mismatch: component raster = %.2f, ",
      "velocity/angle reconstruction = %.2f km/yr"
    ),
    mean_eastward_velocity, rose_res$eastward_speed
  ))
}
cat(sprintf(
  "  Panel b mean eastward velocity: %.2f km/yr (east positive; west negative)\n",
  mean_eastward_velocity
))

rose_stat_label <- sprintf("R = %.2f | %s", rose_res$R_bar, rose_res$p_lab)

rbar_label_x <- 0.53
rbar_label_y <- 0.045
rbar_line_x0 <- rbar_label_x + 0.003
rbar_line_x1 <- rbar_label_x + 0.019
rbar_line_y  <- rbar_label_y + 0.065

panel_b <- ggdraw(rose_res$plot) +
  draw_label("b", x = 0.035, y = 0.965, hjust = 0, vjust = 1,
             fontface = "bold", size = 9) +
  draw_label(rose_stat_label,
             x = rbar_label_x, y = rbar_label_y+0.02, hjust = 0, vjust = 0,
             color = "#d73027", fontface = "italic", size = 6.5) +
  draw_line(x = c(rbar_line_x0, rbar_line_x1),
            y = c(rbar_line_y, rbar_line_y),
            color = "#d73027", linewidth = 0.35)

period_spans <- data.frame(
  xmin  = c(1980, 1990, 2000, 2010, 2020),
  xmax  = c(1989, 1999, 2009, 2019, 2024),
  label = names(period_years)
)
period_spans$x_mid <- (period_spans$xmin + period_spans$xmax) / 2

sen_layers <- function(year, series, slope, linewidth) {
  stopifnot(all(diff(year) == 1), all(is.finite(series)))
  t <- year - min(year)
  fit <- median(series - slope * t) + slope * t

  # Pointwise 95% intervals from a residual bootstrap on the annual grid.
  old_seed <- get0(".Random.seed", envir = .GlobalEnv, inherits = FALSE)
  on.exit({
    if (is.null(old_seed)) rm(".Random.seed", envir = .GlobalEnv)
    else assign(".Random.seed", old_seed, envir = .GlobalEnv)
  })
  set.seed(1980)
  pairs <- combn(seq_along(t), 2)
  i <- pairs[1, ]
  j <- pairs[2, ]
  residuals <- series - fit
  draws <- replicate(2000, {
    y <- fit + sample(residuals, replace = TRUE)
    b <- median((y[j] - y[i]) / (t[j] - t[i]))
    median(y - b * t) + b * t
  })
  ci <- apply(draws, 1, quantile, probs = c(0.025, 0.975))
  line <- data.frame(year, fit, lower = ci[1, ], upper = ci[2, ])
  list(
    geom_ribbon(data = line, aes(x = year, ymin = lower, ymax = upper),
                inherit.aes = FALSE,
                fill = "#d73027", alpha = 0.12),
    geom_line(data = line, aes(x = year, y = fit), inherit.aes = FALSE,
              color = "#d73027", linewidth = linewidth)
  )
}

# Figure S2. Regional mean BI95

if (!"mean_p95" %in% names(ts_df))
  stop("Missing mean_p95 in ts_annual_p95.csv. Rerun step 1.1.")

y_rng  <- range(ts_df$mean_p95, na.rm = TRUE)
y_pad  <- diff(y_rng) * 0.08
y_lim  <- c(y_rng[1] - y_pad * 0.3, y_rng[2] + y_pad * 1.2)

ss_bi <- sens.slope(ts_df$mean_p95)
p_lab_all <- if (ss_bi$p.value < 0.01) "p < 0.01" else sprintf("p = %.2f", ss_bi$p.value)
stat_txt <- sprintf(
  "italic(\"Sen's slope = %+.2f \") * italic(yr^{-1}) * italic(\"  (%s)\")",
  ss_bi$estimates, p_lab_all
)

panel_c_bi <- ggplot(ts_df, aes(x = year, y = mean_p95)) +
  geom_rect(data = period_spans,
            aes(xmin = xmin, xmax = xmax, ymin = -Inf, ymax = Inf, fill = label),
            alpha = 0.10, inherit.aes = FALSE) +
  scale_fill_manual(values = period_cols, guide = "none") +
  geom_text(data = period_spans |> filter(label != "2020-2024"),
            aes(x = x_mid, y = y_lim[2] * 0.975, label = label),
            inherit.aes = FALSE, size = 4.5, vjust = 1,
            color = "grey45", fontface = "bold") +
  geom_line(color = "grey15", linewidth = 1.0) +
  geom_point(color = "grey15", size = 1.2) +
  sen_layers(ts_df$year, ts_df$mean_p95, ss_bi$estimates, linewidth = 0.9) +
  annotate("text", x = 2024, y = y_lim[1] + diff(y_lim) * 0.03,
           label = stat_txt, hjust = 1, vjust = 0,
           size = 2.8, color = "#d73027", parse = TRUE) +
  scale_x_continuous(breaks = seq(1980, 2024, by = 5),
                     expand = expansion(add = 0.5)) +
  scale_y_continuous(limits = y_lim, expand = expansion(mult = c(0, 0))) +
  labs(x = NULL, y = expression("Spatial-mean BI"["95"])) +
  theme_minimal(base_size = 16) +
  theme(legend.position = "none",
        axis.text  = element_text(size = 16, color = "black"),
        axis.title = element_text(size = 16, color = "black"),
        panel.grid.minor = element_blank(),
        panel.grid.major = element_line(color = "grey90", linewidth = 0.28),
        panel.border = element_rect(color = "black", fill = NA, linewidth = SUPP_BORDER_WIDTH),
        plot.margin  = margin(5, 8, 5, 8))

save_png_pdf(supp_bi_timeseries_path, panel_c_bi,
             width = 20, height = 12, units = "cm", dpi = FIG_DPI, bg = "white")
cat("Saved FigureS2.png\n")

# Figure 1c. Upper-quartile longitude of the BI95 = 60 contour

# Convert Sen's slope to km/year at the study-area centroid.
centroid_wgs   <- st_transform(st_centroid(study_area_union), 4326)
mid_lat_deg    <- st_coordinates(centroid_wgs)[1, "Y"]
km_per_deg_lon <- cos(mid_lat_deg * pi / 180) * 111.32

ss_iso   <- sens.slope(iso_ts_rangeland$iso_q75_lon)
x_rng    <- range(iso_ts_rangeland$iso_q75_lon, na.rm = TRUE)
x_pad    <- diff(x_rng) * 0.08
x_ylim   <- c(x_rng[1] - x_pad * 0.3, x_rng[2] + x_pad * 1.2)

panel_c <- ggplot(iso_ts_rangeland, aes(x = year)) +
  geom_rect(data = period_spans,
            aes(xmin = xmin, xmax = xmax, ymin = -Inf, ymax = Inf, fill = label),
            alpha = 0.10, inherit.aes = FALSE) +
  scale_fill_manual(values = period_cols, guide = "none") +
  geom_text(data = period_spans |> filter(label != "2020-2024"),
            aes(x = x_mid, y = x_ylim[1] + diff(x_ylim) * 0.975, label = label),
            inherit.aes = FALSE, size = ANNOTATION_SIZE, vjust = 1,
            color = "grey45", fontface = "bold") +
  geom_line(aes(y = iso_q75_lon),  color = "grey15", linewidth = DATA_LINE_WIDTH) +
  geom_point(aes(y = iso_q75_lon), color = "grey15", size = 0.75) +
  sen_layers(iso_ts_rangeland$year, iso_ts_rangeland$iso_q75_lon,
             ss_iso$estimates, linewidth = 0.45) +
  annotate("text", x = 2024, y = x_ylim[1] + diff(x_ylim) * 0.03,
           label = sprintf(
             "italic(\"Sen's slope = %.2f km \") * italic(yr^{-1}) * italic(\"  (%s)\")",
             ss_iso$estimates * km_per_deg_lon,
             if (ss_iso$p.value < 0.01) "p < 0.01" else sprintf("p = %.2f", ss_iso$p.value)
           ),
           hjust = 1, vjust = 0, size = ANNOTATION_SIZE,
           color = "#d73027", parse = TRUE) +
  annotate("text", x = -Inf, y = Inf, label = "c",
           hjust = -0.18, vjust = 1.25, fontface = "bold", size = PANEL_LABEL_SIZE) +
  scale_x_continuous(breaks = seq(1980, 2024, by = 5),
                     expand = expansion(add = 0.5)) +
  scale_y_continuous(
    name   = "75th-percentile isopleth longitude",
    labels = function(x) sprintf("%.2f\u00B0", x),
    limits = x_ylim, expand = expansion(mult = c(0, 0))
  ) +
  labs(x = NULL) +
  theme_minimal(base_size = BASE_SIZE, base_family = BASE_FAMILY) +
  theme(legend.position = "none",
        text = element_text(family = BASE_FAMILY),
        axis.text  = element_text(size = AXIS_TEXT_SIZE, color = "black"),
        axis.title = element_text(size = AXIS_TITLE_SIZE, color = "black"),
        panel.grid.minor = element_blank(),
        panel.grid.major = element_line(color = "grey90", linewidth = GRID_WIDTH),
        panel.border = element_rect(color = "black", fill = NA, linewidth = BORDER_WIDTH),
        plot.margin  = margin(3, 4, 0.5, 4))

# Figure 1 layout

h_b_frac <- 1.2 / (1.2 + 1.0)
h_c_frac <- 1.0 / (1.2 + 1.0)
rc_x     <- lw_left  / fig_w_cm
rc_w     <- lw_right / fig_w_cm

B_TOP_Y <- 0.955
C_BOTTOM_Y <- 0.045
RIGHT_PANEL_GAP <- 0.035
b_shift  <- 0.08
right_available_h <- B_TOP_Y - C_BOTTOM_Y - RIGHT_PANEL_GAP
b_w <- (rc_w - b_shift) * 0.98
b_h <- right_available_h * h_b_frac
b_x <- rc_x + b_shift
b_y <- B_TOP_Y - b_h
C_EXTRA_HEIGHT <- 0.035
c_h <- right_available_h * h_c_frac + C_EXTRA_HEIGHT

final_fig <- ggdraw() +
  draw_plot(panel_a, x = 0,    y = 0,   width = rc_x, height = 1) +
  draw_plot(panel_b, x = b_x,  y = b_y, width = b_w,  height = b_h) +
  draw_plot(panel_c, x = rc_x, y = C_BOTTOM_Y, width = rc_w, height = c_h)

save_png_pdf(main_figure_path, final_fig,
             width = FIG_WIDTH_MM, height = FIG_HEIGHT_MM,
             units = "mm", dpi = FIG_DPI, bg = "white")
cat("Saved ", main_figure_path, "\n")

# Figure S3. Isopleths at BI95 = 55 and 65

all_years <- 1980:2024

extract_period_contours <- function(bi_level) {
  contour_list <- list()
  for (p_name in names(period_years)) {
    fn <- file.path(data_dir, sprintf("period_mean_p95_%s.tif",
                                      gsub("-", "_", p_name)))
    if (!file.exists(fn)) next
    r_raw <- rast(fn)
    r_max <- global(r_raw, "max", na.rm = TRUE)[1, 1]
    if (is.na(r_max) || r_max < bi_level) next
    ct <- as.contour(r_raw, levels = bi_level)
    if (is.null(ct) || nrow(ct) == 0) next
    ct_sf        <- st_as_sf(ct)
    ct_sf$Period <- p_name
    ct_clip      <- suppressWarnings(st_intersection(ct_sf, study_area_union))
    if (nrow(ct_clip) > 0) contour_list[[p_name]] <- ct_clip
  }
  if (length(contour_list) == 0) return(NULL)
  out        <- do.call(rbind, contour_list)
  out$Period <- factor(out$Period, levels = names(period_years))
  out
}

contours_55 <- extract_period_contours(55)
contours_65 <- extract_period_contours(65)

make_sens_map <- function(contours_df, bi_val, panel_label,
                          velo_x = 0.01, velo_y = 0.01,
                          iso_x  = 0.20, iso_y  = 0.01) {
  main_map <- ggplot() +
    geom_tile(data = df_velo, aes(x = x, y = y, fill = VeloVal)) +
    scale_fill_gradientn(colors = velo_colors, values = velo_values,
                         limits = c(0, 40), oob = squish,
                         na.value = "grey92", guide = "none") +
    geom_sf(data = eco_shp, fill = NA, color = "black", linewidth = 0.65) +
    { if (!is.null(contours_df))
        geom_sf(data = contours_df |> filter(Period != "2020-2024"),
                aes(color = Period), linewidth = 1.1) } +
    scale_color_manual(values = period_cols, guide = "none") +
    geom_segment(
      data = df_vec, aes(x = x, y = y, xend = x + u_s, yend = y + v_s),
      arrow = arrow(length = unit(0.20, "cm"), type = "open"),
      color = "grey15", alpha = 0.85, linewidth = 0.55
    ) +
    coord_sf(crs         = st_crs(5070),
             default_crs = st_crs(5070),
             xlim        = c(bbox_sgp["xmin"] - map_pad, bbox_sgp["xmax"] + map_pad),
             ylim        = c(bbox_sgp["ymin"] - map_pad, bbox_sgp["ymax"] + map_pad),
             expand      = FALSE) +
    annotate("text", x = -Inf, y = Inf, label = panel_label,
             hjust = -0.3, vjust = 1.4, fontface = "bold", size = 7) +
    labs(x = NULL, y = NULL) +
    theme_minimal(base_size = 16) +
    theme(axis.text = element_text(size = 13, color = "black"),
          panel.border = element_rect(color = "black", fill = NA, linewidth = SUPP_BORDER_WIDTH),
          panel.grid.major = element_line(color = "grey88", linewidth = 0.25),
          plot.margin = margin(5, 4, 5, 5))

  leg_velo <- cowplot::get_legend(
    ggplot(df_velo, aes(x = x, y = y, fill = VeloVal)) + geom_tile() +
      scale_fill_gradientn(colors = velo_colors, values = velo_values,
                           limits = c(0, 40), oob = squish,
                           name = bquote(bold(atop("BI"["95"]*" velocity",
                                                   "(km yr"^{-1}*")"))),
                           breaks = c(0, 10, 20, 30, 40),
                           guide = guide_colorbar(barwidth = 1.1, barheight = 7,
                                                  title.position = "top",
                                                  title.hjust = 0.5)) +
      theme(legend.background = element_blank(),
            legend.title = element_text(size = 16.5),
            legend.text  = element_text(size = 15.6)))

  dummy_iso <- if (!is.null(contours_df)) {
    ggplot() +
      geom_sf(data = contours_df |> filter(Period != "2020-2024"),
              aes(color = Period)) +
      scale_color_manual(
        values = period_cols,
        name   = bquote(bold("BI"["95"]*" = "*.(bi_val)*" isopleth")),
        guide  = guide_legend(keywidth = unit(0.9, "cm"), keyheight = unit(0.6, "cm"),
                              title.position = "top")) +
      theme(legend.background    = element_blank(),
            legend.key           = element_blank(),
            legend.box.background = element_blank(),
            legend.title = element_text(size = 16.5, face = "bold"),
            legend.text  = element_text(size = 15.6))
  } else NULL

  leg_iso <- if (!is.null(dummy_iso)) cowplot::get_legend(dummy_iso) else NULL

  p <- ggdraw(main_map) +
    draw_grob(leg_velo, x = velo_x, y = velo_y, width = 0.14, height = 0.55)
  if (!is.null(leg_iso))
    p <- p + draw_grob(leg_iso, x = iso_x, y = iso_y, width = 0.28, height = 0.40)
  p
}

sens_map_55 <- make_sens_map(contours_55, 55, "a",
                             velo_x = 0.15, velo_y = -0.1,
                             iso_x  = 0.28, iso_y  = -0.08)
sens_map_65 <- make_sens_map(contours_65, 65, "b",
                             velo_x = 0.15, velo_y = -0.1,
                             iso_x  = 0.28, iso_y  = -0.08)

fig_sens_a <- plot_grid(sens_map_55, sens_map_65,
                        ncol = 2, align = "hv", axis = "tblr")
save_png_pdf(sens_isopleths_path, fig_sens_a,
             width = 40, height = 22, units = "cm", dpi = FIG_DPI, bg = "white")
cat("Saved FigureS3.png\n")

# Figure S4. Median and 90th-percentile longitude

ts_q50 <- iso_lon_df |> filter(!is.na(iso_q50_lon)) |>
  transmute(year, lon = iso_q50_lon)
ts_q90 <- iso_lon_df |> filter(!is.na(iso_q90_lon)) |>
  transmute(year, lon = iso_q90_lon)

make_sens_ts <- function(ts_data, pct_label, panel_label) {
  ss       <- sens.slope(ts_data$lon)
  rng      <- range(ts_data$lon, na.rm = TRUE)
  rng_pad  <- diff(rng) * 0.08
  ylim     <- c(rng[1] - rng_pad * 0.3, rng[2] + rng_pad * 1.2)

  ggplot(ts_data, aes(x = year)) +
    geom_rect(data = period_spans,
              aes(xmin = xmin, xmax = xmax, ymin = -Inf, ymax = Inf, fill = label),
              alpha = 0.10, inherit.aes = FALSE) +
    scale_fill_manual(values = period_cols, guide = "none") +
    geom_text(data = period_spans |> filter(label != "2020-2024"),
              aes(x = x_mid, y = ylim[1] + diff(ylim) * 0.975, label = label),
              inherit.aes = FALSE, size = 4.5, vjust = 1,
              color = "grey45", fontface = "bold") +
    geom_line(aes(y = lon),  color = "grey15", linewidth = 1.0) +
    geom_point(aes(y = lon), color = "grey15", size = 1.2) +
    sen_layers(ts_data$year, ts_data$lon, ss$estimates, linewidth = 0.9) +
    annotate("text", x = 2024, y = ylim[1] + diff(ylim) * 0.03,
             label = sprintf(
               "italic(\"Sen's slope = %.2f km \") * italic(yr^{-1}) * italic(\"  (%s)\")",
               ss$estimates * km_per_deg_lon,
               if (ss$p.value < 0.01) "p < 0.01" else sprintf("p = %.2f", ss$p.value)
             ),
             hjust = 1, vjust = 0, size = 4.75,
             color = "#d73027", parse = TRUE) +
    annotate("text", x = -Inf, y = Inf, label = panel_label,
             hjust = -0.3, vjust = 1.4, fontface = "bold", size = 7) +
    scale_x_continuous(breaks = seq(1980, 2024, by = 5),
                       expand = expansion(add = 0.5)) +
    scale_y_continuous(
      name   = sprintf("%sth-percentile isopleth longitude", pct_label),
      labels = function(x) sprintf("%.2f\u00B0", x),
      limits = ylim, expand = expansion(mult = c(0, 0))
    ) +
    labs(x = NULL) +
    theme_minimal(base_size = 16) +
    theme(legend.position = "none",
          axis.text  = element_text(size = 16, color = "black"),
          axis.title = element_text(size = 16, color = "black"),
          panel.grid.minor = element_blank(),
          panel.grid.major = element_line(color = "grey90", linewidth = 0.28),
          panel.border = element_rect(color = "black", fill = NA, linewidth = SUPP_BORDER_WIDTH),
          plot.margin  = margin(5, 8, 5, 8))
}

sens_ts_50 <- make_sens_ts(ts_q50, "50", "a")
sens_ts_90 <- make_sens_ts(ts_q90, "90", "b")

fig_sens_c <- plot_grid(sens_ts_50, sens_ts_90, ncol = 1, align = "v", axis = "lr")
save_png_pdf(sens_longitude_path, fig_sens_c,
             width = SUPP_C_WIDTH_CM, height = SUPP_C_HEIGHT_CM,
             units = "cm", dpi = FIG_DPI, bg = "white")
cat("Saved FigureS4.png\n")
