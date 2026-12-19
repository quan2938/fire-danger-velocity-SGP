# WUI exposure periods by polygon at BI95 = 60 (Figure S9).

.config <- if (file.exists("code/00_config.R")) "code/00_config.R" else "../00_config.R"
if (!file.exists(.config)) stop("Open FireVelocity.Rproj before running this script.")
source(.config, local = TRUE, chdir = TRUE, encoding = "UTF-8")

library(sf)
library(dplyr)
library(ggplot2)
library(cowplot)
library(ggspatial)

wui_exposure_gpkg <- wui_polygons
res_rds <- wui_results
shp_path <- boundary_file
out_png <- file.path(supp_dir, "FigureS9.png")

FIG_WIDTH_MM  <- 95
FIG_HEIGHT_MM <- 100
FIG_DPI       <- 600

BASE_FAMILY <- "sans"
BASE_SIZE   <- 7.5
AXIS_TEXT_SIZE <- 7
LEGEND_TEXT_SIZE <- 6.7
LEGEND_TITLE_SIZE <- 7.2
PANEL_LABEL_SIZE <- 2.9
ANNOTATION_SIZE <- 2.4
BORDER_WIDTH <- 0.5
GRID_WIDTH <- 0.12
MAP_BOUNDARY_WIDTH <- 0.32

if (.Platform$OS.type == "windows") {
  windowsFonts(sans = windowsFont("Arial"))
}

required_files <- c(wui_exposure_gpkg, res_rds, shp_path)
missing_files <- required_files[!file.exists(required_files)]
if (length(missing_files) > 0) {
  stop("Missing required inputs:\n  ", paste(missing_files, collapse = "\n  "), call. = FALSE)
}

wui_sf <- st_read(wui_exposure_gpkg, quiet = TRUE)
stopifnot(all(c("first_wui_yr", "grid_cell", "area_km2") %in% names(wui_sf)))

res <- readRDS(res_rds)[["60"]]
cell_arr <- res |> distinct(cell, arr)
stopifnot(!any(duplicated(cell_arr$cell)))

sgp_5070 <- st_read(shp_path, quiet = TRUE) |> st_make_valid() |> st_transform(5070)
map_bbox <- st_bbox(sgp_5070)

# Match the fitted arrival year by EPSG:5070 cell.
wui_sf <- wui_sf |>
  filter(!is.na(first_wui_yr)) |>
  mutate(arr = cell_arr$arr[match(as.integer(grid_cell), cell_arr$cell)],
         first = as.integer(first_wui_yr),
         eff = ifelse(is.na(arr), NA_integer_, pmax(arr, first)),
         is_baseline = !is.na(arr) & first == 1990L & arr <= 1990L)

period_levels <- c("Baseline (\u22641990)", "1990-1999", "2000-2009",
                   "2010-2019", "2020-2024", "Never exposed")
period_cols <- c("Baseline (\u22641990)" = "#E4E4E4",
                 "1990-1999" = "#B9DDB1",
                 "2000-2009" = "#8EC6E8",
                 "2010-2019" = "#FDBF6F",
                 "2020-2024" = "#9E1F1F",
                 "Never exposed" = "#6B6B6B")

wui_period_sf <- wui_sf |>
  mutate(
    exposure_period = case_when(
      is.na(eff)       ~ "Never exposed",
      is_baseline      ~ "Baseline (\u22641990)",
      eff <= 1999      ~ "1990-1999",
      eff <= 2009      ~ "2000-2009",
      eff <= 2019      ~ "2010-2019",
      TRUE             ~ "2020-2024"
    ),
    exposure_period = factor(exposure_period, levels = period_levels)
  )

area_all <- sum(wui_period_sf$area_km2)
area_exp <- sum(wui_period_sf$area_km2[!is.na(wui_period_sf$eff)])
pct_exp   <- area_exp / area_all * 100
pct_never <- 100 - pct_exp
map_anno <- sprintf("Exposed: %.0f%%\nNever: %.0f%%", pct_exp, pct_never)
cat(sprintf("   WUI total %.0f km2, exposed %.0f km2 (%.1f%%)\n", area_all, area_exp, pct_exp))

p_map <- ggplot() +
  geom_sf(data = sgp_5070, fill = "grey97", color = "black", linewidth = MAP_BOUNDARY_WIDTH) +
  geom_sf(data = wui_period_sf, aes(fill = exposure_period), color = NA) +
  scale_fill_manual(values = period_cols, drop = FALSE, guide = "none") +
  annotate("text",
           x = map_bbox["xmin"] - 44000, y = map_bbox["ymax"] - 43000,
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
  coord_sf(crs = st_crs(5070), default_crs = st_crs(5070), datum = sf::st_crs(4269),
           expand = FALSE,
           xlim = c(map_bbox["xmin"] - 50000, map_bbox["xmax"] + 50000),
           ylim = c(map_bbox["ymin"] - 50000, map_bbox["ymax"] + 50000)) +
  labs(x = NULL, y = NULL) +
  theme_minimal(base_size = BASE_SIZE, base_family = BASE_FAMILY) +
  theme(text = element_text(family = BASE_FAMILY),
        panel.border = element_rect(color = "black", fill = NA, linewidth = BORDER_WIDTH),
        panel.grid.major = element_line(color = "grey88", linewidth = GRID_WIDTH),
        panel.grid.minor = element_blank(),
        axis.text = element_text(size = AXIS_TEXT_SIZE, color = "black"),
        legend.position = "none",
        plot.margin = margin(5, 4, 5, 5))

pa_legend <- cowplot::get_legend(
  ggplot(wui_period_sf |> st_drop_geometry(), aes(fill = exposure_period)) +
    geom_bar(aes(x = exposure_period), color = "gray", linewidth = 0.2) +
    scale_fill_manual(values = period_cols, drop = FALSE, name = "Exposure period",
                      guide = guide_legend(keywidth = unit(0.45, "cm"), keyheight = unit(0.24, "cm"),
                                           title.position = "top",
                                           title.theme = element_text(margin = margin(b = 2)))) +
    theme(legend.background = element_blank(), legend.key = element_blank(),
          text = element_text(family = BASE_FAMILY),
          legend.title = element_text(size = LEGEND_TITLE_SIZE, face = "bold"),
          legend.text = element_text(size = LEGEND_TEXT_SIZE))
)

panel_a <- ggdraw(p_map) +
  draw_grob(pa_legend, x = 0.18, y = -0.02, width = 0.26, height = 0.38)

ggsave(out_png, panel_a, width = FIG_WIDTH_MM, height = FIG_HEIGHT_MM,
       units = "mm", dpi = FIG_DPI, bg = "white")
