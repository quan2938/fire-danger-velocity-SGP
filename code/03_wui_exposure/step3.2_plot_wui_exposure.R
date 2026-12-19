# WUI exposure at BI95 thresholds of 60, 58 and 62 (Figures 4, S6 and S7).

.config <- if (file.exists("code/00_config.R")) "code/00_config.R" else "../00_config.R"
if (!file.exists(.config)) stop("Open FireVelocity.Rproj before running this script.")
source(.config, local = TRUE, chdir = TRUE, encoding = "UTF-8")

suppressPackageStartupMessages({
  library(sf); library(terra); library(dplyr); library(ggplot2)
  library(cowplot); library(scales); library(ggspatial)
})

if (!file.exists(wui_results)) stop("Run step 3.1 first.")
shp_path <- boundary_file
exposure <- readRDS(wui_results)
ref_rast <- read_wui_bi95()[[1]]

FIG_WIDTH_MM  <- 180
FIG_HEIGHT_MM <- 100
FIG_DPI       <- 600

BASE_FAMILY <- "sans"
BASE_SIZE   <- 7.5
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

if (.Platform$OS.type == "windows") {
  windowsFonts(sans = windowsFont("Arial"))
}

plot_exposure <- function(threshold, output) {
  network <- sf::sf_proj_network()
  on.exit(sf::sf_proj_network(network), add = TRUE)
  sf::sf_proj_network(FALSE)
  poly <- exposure[[as.character(threshold)]]
  fig4_png <- paste0(output, ".png")
  fig4_pdf <- paste0(output, ".pdf")
  message(basename(output), " (BI95 > ", threshold, ")")
  poly <- poly |> filter(!is.na(cell), is.finite(area_km2), area_km2 > 0)
  tot_area <- sum(poly$area_km2)

  sgp_sf   <- st_read(shp_path, quiet = TRUE) |> st_make_valid() |> st_transform(5070)
  map_bbox_5070 <- st_bbox(sgp_sf)

  fig_w_cm    <- FIG_WIDTH_MM / 10
  fig_h_cm    <- FIG_HEIGHT_MM / 10
  map_data_ar <- diff(c(map_bbox_5070["xmin"] - 50000, map_bbox_5070["xmax"] + 50000)) /
    diff(c(map_bbox_5070["ymin"] - 50000, map_bbox_5070["ymax"] + 50000))
  lw_left  <- fig_h_cm * map_data_ar

  # Panel a. Assign each cell the period with the largest WUI area.
  period_levels <- c("Baseline (\u22641990)", "1990-1999", "2000-2009",
                     "2010-2019", "2020-2024", "Never exposed")
  period_cols <- c("Baseline (\u22641990)" = "#E4E4E4",
                   "1990-1999" = "#B9DDB1",
                   "2000-2009" = "#8EC6E8",
                   "2010-2019" = "#FDBF6F",
                   "2020-2024" = "#9E1F1F",
                   "Never exposed" = "#6B6B6B")

  cell_period_area <- poly |>
    mutate(
      exposure_period = case_when(
        is.na(eff)                         ~ "Never exposed",
        as.character(cls) == "Baseline exposed" ~ "Baseline (\u22641990)",
        eff <= 1999 ~ "1990-1999",
        eff <= 2009 ~ "2000-2009",
        eff <= 2019 ~ "2010-2019",
        TRUE        ~ "2020-2024"
      ),
      exposure_period = factor(exposure_period, levels = period_levels)
    ) |>
    group_by(cell, exposure_period) |>
    summarise(area_km2 = sum(area_km2, na.rm = TRUE), .groups = "drop")

  cell_summary <- cell_period_area |>
    group_by(cell) |>
    arrange(desc(area_km2), .by_group = TRUE) |>
    summarise(dominant_period = as.character(first(exposure_period)),
              total_wui_area_km2 = sum(area_km2), .groups = "drop") |>
    mutate(dominant_period = factor(dominant_period, levels = period_levels))

  cell_xy <- terra::xyFromCell(ref_rast, cell_summary$cell)
  cell_summary$x <- cell_xy[, 1]
  cell_summary$y <- cell_xy[, 2]

  area_exposed <- sum(poly$area_km2[!is.na(poly$eff)])
  pct_exp  <- area_exposed / tot_area * 100
  pct_neve <- 100 - pct_exp
  map_anno <- sprintf("Exposed: %.0f%%\nNever: %.0f%%", pct_exp, pct_neve)
  cat(sprintf("   exposed %.0f km2 (%.1f%%) of %.0f km2\n", area_exposed, pct_exp, tot_area))

  cell_res <- res(ref_rast)
  tile_width <- abs(cell_res[1]); tile_height <- abs(cell_res[2])

  legend_guide <- guide_legend(
    keywidth = unit(0.45, "cm"), keyheight = unit(0.24, "cm"),
    title.position = "top", title.theme = element_text(margin = margin(b = 2))
  )

  p_map <- ggplot() +
    geom_sf(data = sgp_sf, fill = "grey97", color = "black", linewidth = MAP_BOUNDARY_WIDTH) +
    geom_tile(data = cell_summary, aes(x = x, y = y, fill = dominant_period),
              width = tile_width, height = tile_height, color = NA) +
    geom_sf(data = sgp_sf, fill = NA, color = "black", linewidth = MAP_BOUNDARY_WIDTH) +
    scale_fill_manual(values = period_cols, drop = TRUE, name = "Exposure period",
                      guide = legend_guide) +
    annotate("text", x = map_bbox_5070["xmin"] + 8000, y = map_bbox_5070["ymax"] - 39000,
             label = map_anno, hjust = 0, vjust = 1, size = ANNOTATION_SIZE,
             lineheight = 1.25, color = "black", fontface = "bold") +
    annotate("text", x = -Inf, y = Inf, label = "a", hjust = -0.18, vjust = 1.25,
             fontface = "bold", size = PANEL_LABEL_SIZE, color = "black") +
    annotation_scale(location = "br", style = "bar",
                     pad_x = unit(0.2, "cm"), pad_y = unit(0.15, "cm"),
                     width_hint = 0.24, height = unit(0.11, "cm"),
                     line_width = 0.25, text_cex = 0.5) +
    annotation_north_arrow(location = "tr", pad_x = unit(0.12, "cm"), pad_y = unit(0.3, "cm"),
                           style = north_arrow_fancy_orienteering(text_size = 5),
                           height = unit(0.8, "cm"), width = unit(0.7, "cm")) +
    coord_sf(crs = st_crs(5070), default_crs = st_crs(5070), datum = st_crs(4269),
             xlim = c(map_bbox_5070["xmin"] - 25000, map_bbox_5070["xmax"] + 25000),
             ylim = c(map_bbox_5070["ymin"] - 25000, map_bbox_5070["ymax"] + 25000),
             expand = FALSE) +
    labs(x = NULL, y = NULL) +
    theme_minimal(base_size = BASE_SIZE, base_family = BASE_FAMILY) +
    theme(panel.border = element_rect(color = "black", fill = NA, linewidth = BORDER_WIDTH),
          panel.grid.major = element_line(color = "grey88", linewidth = GRID_WIDTH),
          axis.text = element_text(size = AXIS_TEXT_SIZE, color = "black"),
          legend.position = "none",
          plot.margin = margin(5, 4, 5, 5))

  pa_legend <- cowplot::get_legend(
    ggplot(cell_summary, aes(fill = dominant_period)) +
      geom_bar(aes(x = dominant_period), color = "gray", linewidth = 0.2) +
      scale_fill_manual(values = period_cols, drop = FALSE, name = "Exposure period",
                        guide = legend_guide) +
      theme(legend.background = element_blank(), legend.key = element_blank(),
            text = element_text(family = BASE_FAMILY),
            legend.title = element_text(size = LEGEND_TITLE_SIZE, face = "bold"),
            legend.text = element_text(size = LEGEND_TEXT_SIZE))
  )
  panel_a <- ggdraw(p_map) +
    draw_grob(pa_legend, x = 0.19, y = 0.001, width = 0.24, height = 0.36)

  # Panel b. Newly exposed area by pathway.
  PATH_LEVELS <- c("Fire danger catching up", "Building into danger", "Concurrent")
  path_cols_b <- c("Fire danger catching up" = "#2166ac",
                   "Building into danger"    = "#d73027",
                   "Concurrent"              = "#9E9E9E")
  PERIOD_LEVELS_B <- c("1990-1999", "2000-2009", "2010-2019", "2020-2024")

  per_b <- poly |>
    filter(as.character(cls) %in% PATH_LEVELS, !is.na(eff)) |>
    mutate(period = cut(eff, breaks = c(1989, 1999, 2009, 2019, 2024),
                        labels = PERIOD_LEVELS_B),
           path = factor(as.character(cls), levels = PATH_LEVELS)) |>
    group_by(period, path) |>
    summarise(area_km2 = sum(area_km2), .groups = "drop") |>
    tidyr::complete(period, path, fill = list(area_km2 = 0))
  per_b$period <- factor(as.character(per_b$period), levels = PERIOD_LEVELS_B)
  per_b$lbl <- ifelse(per_b$area_km2 > 0,
                      formatC(round(per_b$area_km2), format = "d", big.mark = ","), "")

  # Extrapolate only the catching-up area from 2020-2024 to the full decade.
  YEARS_OBS <- 5; YEARS_FULL <- 10
  proj_b <- per_b |>
    filter(period == "2020-2024") |>
    mutate(area_km2 = ifelse(path == "Fire danger catching up", area_km2 * YEARS_FULL / YEARS_OBS, area_km2),
           period = factor(as.character(period), levels = PERIOD_LEVELS_B))
  lab_b <- per_b
  is_proj <- lab_b$period == "2020-2024" & lab_b$path == "Fire danger catching up"
  lab_b$y_lab <- ifelse(is_proj, proj_b$area_km2[proj_b$path == "Fire danger catching up"], lab_b$area_km2)
  lab_b$lbl[is_proj] <- paste0("~", formatC(round(lab_b$y_lab[is_proj]), format = "d", big.mark = ","))
  obs_lab_b <- per_b |> filter(period == "2020-2024") |>
    mutate(lbl = ifelse(path == "Fire danger catching up", lbl, ""))

  DODGE_B <- position_dodge(width = 0.8)
  period_cols_b <- c("1990-1999" = "#7A7A7A", "2000-2009" = "#8EC6E8",
                     "2010-2019" = "#E84A3C", "2020-2024" = "#9E1F1F")
  shade_b <- data.frame(period = factor(PERIOD_LEVELS_B, levels = PERIOD_LEVELS_B),
                        xmin = seq_along(PERIOD_LEVELS_B) - 0.46,
                        xmax = seq_along(PERIOD_LEVELS_B) + 0.46)
  panel_b <- ggplot(per_b, aes(x = period, y = area_km2, fill = path)) +
    geom_rect(data = shade_b,
              aes(xmin = xmin, xmax = xmax, ymin = -Inf, ymax = Inf, fill = period),
              alpha = 0.12, inherit.aes = FALSE, show.legend = FALSE) +
    geom_col(data = proj_b, position = DODGE_B, width = 0.74, alpha = 0.6) +
    geom_col(data = per_b, position = DODGE_B, width = 0.74) +
    geom_text(data = lab_b, aes(y = y_lab, label = lbl), position = DODGE_B, vjust = -0.4,
              size = ANNOTATION_SIZE * 0.85, color = "grey25") +
    geom_text(data = obs_lab_b, aes(y = area_km2, label = lbl), position = DODGE_B, vjust = -0.4,
              size = ANNOTATION_SIZE * 0.85, color = "grey15") +
    scale_fill_manual(values = c(path_cols_b, period_cols_b), breaks = PATH_LEVELS, name = NULL,
                      labels = c("Catching up", "Building into danger", "Concurrent"),
                      guide = guide_legend(nrow = 3)) +
    scale_x_discrete(limits = PERIOD_LEVELS_B, expand = expansion(add = 0.5),
                     labels = c("1990-1999", "2000-2009", "2010-2019", "2020-2029")) +
    annotate("text", x = -Inf, y = Inf, label = "b", hjust = -0.3, vjust = 1.4,
             fontface = "bold", size = PANEL_LABEL_SIZE, color = "black") +
    scale_y_continuous(name = "Newly exposed WUI area (km\u00b2)", labels = scales::comma,
                       expand = expansion(mult = c(0, 0.12))) +
    labs(x = NULL) +
    theme_minimal(base_size = BASE_SIZE, base_family = BASE_FAMILY) +
    theme(panel.border = element_rect(color = "black", fill = NA, linewidth = BORDER_WIDTH),
          panel.grid.minor = element_blank(),
          panel.grid.major.x = element_blank(),
          panel.grid.major.y = element_line(color = "grey90", linewidth = GRID_WIDTH),
          axis.text = element_text(size = AXIS_TEXT_SIZE, color = "black"),
          axis.title = element_text(size = AXIS_TITLE_SIZE, color = "black"),
          legend.position = c(0.04, 0.86), legend.justification = c(0, 1),
          legend.background = element_blank(),
          legend.text = element_text(size = LEGEND_TEXT_SIZE),
          legend.key.size = unit(0.28, "cm"),
          legend.margin = margin(0, 0, 0, 0),
          plot.margin = margin(5, 8, 5, 8))

  # Panel c. One observation per catching-up cell.
  d_catch <- poly |> filter(as.character(cls) == "Fire danger catching up")
  cu <- d_catch |>
    group_by(cell) |>
    summarise(arr = first(arr), area_km2 = sum(area_km2), .groups = "drop")
  # Panel c and the rank correlation use geographic longitude.
  centers <- terra::xyFromCell(ref_rast, cu$cell)
  cu$lon <- sf::sf_project("EPSG:5070", "EPSG:4326", centers, authority_compliant = FALSE)[, 1]
  if (any(!is.finite(cu$lon))) stop("Failed to convert cell centers to longitude.")

  sp <- cor.test(cu$lon, cu$arr, method = "spearman", exact = FALSE)
  cat(sprintf("   Spearman r = %.3f, p = %.4g, n = %d\n", sp$estimate, sp$p.value, nrow(cu)))
  p_str <- if (sp$p.value < 0.001) "< 0.001" else sprintf("= %.3f", sp$p.value)
  sp_label <- sprintf("\u03c1 = %.2f | p %s", sp$estimate, p_str)

  p_scatter <- ggplot(cu, aes(x = lon, y = arr)) +
    geom_smooth(method = "lm", formula = y ~ x, se = TRUE, color = "#b2182b", fill = "#f4a582",
                linewidth = DATA_LINE_WIDTH, alpha = 0.25) +
    geom_point(aes(size = area_km2), alpha = 0.72, color = "#d73027") +
    geom_hline(yintercept = c(1994.5, 1999.5, 2004.5, 2009.5, 2014.5, 2019.5),
               color = "grey75", linewidth = GRID_WIDTH) +
    scale_size_area(max_size = 2.6, breaks = c(25, 50, 100), name = "WUI Area (km\u00b2)",
                    guide = guide_legend(override.aes = list(alpha = 0.8), nrow = 1)) +
    annotate("text", x = Inf, y = -Inf, label = sp_label, hjust = 1.05, vjust = -0.6,
             size = ANNOTATION_SIZE, color = "#d73027") +
    annotate("text", x = -Inf, y = Inf, label = "c", hjust = -0.3, vjust = 1.4,
             fontface = "bold", size = PANEL_LABEL_SIZE, color = "black") +
    scale_x_continuous(breaks = seq(-106, -93, by = 2),
                       labels = function(x) sprintf("%.0f\u00b0W", abs(x))) +
    scale_y_continuous(breaks = seq(1990, 2024, by = 5),
                       expand = expansion(mult = c(0.01, 0.05))) +
    coord_cartesian(ylim = c(1989, NA)) +
    labs(x = NULL, y = sprintf("Trend-crossing year of BI95 > %d", threshold)) +
    theme_minimal(base_size = BASE_SIZE, base_family = BASE_FAMILY) +
    theme(axis.text = element_text(size = AXIS_TEXT_SIZE, color = "black"),
          axis.title = element_text(size = AXIS_TITLE_SIZE, color = "black"),
          legend.position = "bottom",
          panel.border = element_rect(color = "black", fill = NA, linewidth = BORDER_WIDTH),
          panel.grid.minor = element_blank(),
          panel.grid.major.x = element_line(color = "grey88", linewidth = GRID_WIDTH),
          panel.grid.major.y = element_blank(),
          plot.margin = margin(5, 8, 4, 8))

  panel_c_legend <- cowplot::get_legend(
    p_scatter + theme(legend.position = "bottom",
                      legend.text = element_text(size = LEGEND_TEXT_SIZE),
                      legend.title = element_text(size = LEGEND_TITLE_SIZE)))
  panel_c <- p_scatter + theme(legend.position = "none")

  aligned_right <- cowplot::align_plots(panel_b, panel_c, align = "v", axis = "lr")
  panel_b <- aligned_right[[1]]
  panel_c <- aligned_right[[2]]

  # Panel layout
  PLOT_LEFT <- 0.000; PLOT_RIGHT <- 0.985; PLOT_BOTTOM <- 0.000; PLOT_TOP <- 1.000
  COL_GAP <- 0.045; RIGHT_GAP <- 0.085; RIGHT_TOP_ADJ <- 0.055; RIGHT_BOTTOM_ADJ <- 0.04
  C_PANEL_UP_SHIFT <- 0.050

  left_w  <- lw_left / fig_w_cm
  right_x <- PLOT_LEFT + left_w + COL_GAP
  right_w <- PLOT_RIGHT - right_x
  plot_h  <- PLOT_TOP - PLOT_BOTTOM

  b_h <- 0.41
  c_y_base <- PLOT_BOTTOM + RIGHT_BOTTOM_ADJ
  b_y <- PLOT_TOP - RIGHT_TOP_ADJ - b_h
  C_EXTRA_HEIGHT <- 0.05
  c_h <- b_h
  c_y <- c_y_base + C_PANEL_UP_SHIFT
  c_legend_x <- right_x + right_w * 0.23
  c_legend_y <- c_y - 0.050
  c_legend_w <- right_w * 0.72
  c_legend_h <- 0.045

  final_fig <- ggdraw() +
    draw_plot(panel_a, x = PLOT_LEFT, y = PLOT_BOTTOM, width = left_w, height = plot_h) +
    draw_plot(panel_b, x = right_x, y = b_y, width = right_w, height = b_h) +
    draw_plot(panel_c, x = right_x, y = c_y, width = right_w, height = c_h) +
    draw_grob(panel_c_legend, x = c_legend_x, y = c_legend_y,
              width = c_legend_w, height = c_legend_h)

  ggsave(fig4_png, final_fig, width = FIG_WIDTH_MM, height = FIG_HEIGHT_MM,
         units = "mm", dpi = FIG_DPI, bg = "white")
  pdf_device <- if (capabilities("cairo")) grDevices::cairo_pdf else grDevices::pdf
  ggsave(fig4_pdf, final_fig, width = FIG_WIDTH_MM, height = FIG_HEIGHT_MM,
         units = "mm", device = pdf_device, bg = "white")
}

plot_exposure(60, file.path(main_dir, "Figure4"))
plot_exposure(58, file.path(supp_dir, "FigureS6"))
plot_exposure(62, file.path(supp_dir, "FigureS7"))
