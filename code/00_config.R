# Loaded with chdir = TRUE from each analysis script.
project_dir <- normalizePath("..", winslash = "/", mustWork = TRUE)
if (!file.exists(file.path(project_dir, "FireVelocity.Rproj"))) {
  stop("Open FireVelocity.Rproj and source an analysis script.")
}
bi_dir <- file.path(project_dir, "NFDRS_BI")
boundary_file <- file.path(bi_dir, "boundary", "sgp.shp")
mtbs_file <- file.path(bi_dir, "fire", "MTBS_wildfire_points_sgp_1984-2024.shp")
wui_file <- file.path(bi_dir, "wui", "SILVIS lab WUI 4th_sgp_onlyWUI.shp")
wui_dir <- file.path(project_dir, "intermediate", "wui")
wui_years <- 1980:2024
wui_polygons <- file.path(wui_dir, "wui_polygons.gpkg")
wui_results <- file.path(wui_dir, "wui_exposure.rds")
velocity_dir <- file.path(project_dir, "intermediate", "velocity")
wui_bi95 <- file.path(velocity_dir, "dom", sprintf("annual_p95_%d.tif", wui_years))
read_wui_bi95 <- function() {
  missing <- wui_bi95[!file.exists(wui_bi95)]
  if (length(missing)) stop("Run Step 1.1 for dom. Missing: ", paste(missing, collapse = ", "))
  annual <- terra::rast(wui_bi95)
  if (terra::nlyr(annual) != length(wui_years) || !terra::same.crs(annual, "EPSG:5070")) {
    stop("Expected one EPSG:5070 layer per year from Step 1.1.")
  }
  annual
}
attribution_dir <- file.path(project_dir, "intermediate", "attribution")
main_dir <- file.path(project_dir, "figures", "main")
supp_dir <- file.path(project_dir, "figures", "supplementary")
for (folder in c(velocity_dir, attribution_dir, wui_dir, main_dir, supp_dir)) {
  if (!dir.exists(folder) && !dir.create(folder, recursive = TRUE)) stop("Cannot create ", folder)
}
scenarios <- c("dom", "dom_detrendT", "dom_detrendM", "dom_detrendW",
               "dom_detrendP", "dom_detrendS", "dom_detrendAll")
message("Project: ", project_dir)
