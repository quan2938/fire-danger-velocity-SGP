# Annual BI95 and climate velocity in the Southern Great Plains, 1980-2024.
# Scenarios: dom, dom_detrendT, dom_detrendM, dom_detrendW, dom_detrendP, dom_detrendS, dom_detrendAll
scenario_id <- "dom"

.config <- if (file.exists("code/00_config.R")) "code/00_config.R" else "../00_config.R"
if (!file.exists(.config)) stop("Open FireVelocity.Rproj before running this script.")
source(.config, local = TRUE, chdir = TRUE, encoding = "UTF-8")

if (!scenario_id %in% scenarios) stop("Unknown scenario: ", scenario_id)
library(terra)
is_factual <- scenario_id == "dom"

# Use local PROJ grids.
if ("projNetwork" %in% getNamespaceExports("terra")) terra::projNetwork(FALSE)
library(raster)
library(VoCC)
library(ncdf4)
library(sf)
# Inputs and analysis settings

input_dir     <- bi_dir
input_subds   <- "bi"
shp_path      <- boundary_file
output_root   <- velocity_dir
run_tag       <- "p95"

years        <- 1980:2024
pctl         <- 0.95
th_years     <- 35
gradient_min <- 0
velocity_cap <- 100
target_crs   <- "EPSG:5070"
TARGET_BI    <- 60

input_pattern <- sprintf("BI_%%d_%s.nc", scenario_id)
inputs <- file.path(input_dir, sprintf(input_pattern, years))
if (any(!file.exists(inputs))) {
  stop("Missing daily BI inputs:\n", paste(inputs[!file.exists(inputs)], collapse = "\n"))
}

output_dir  <- file.path(output_root, scenario_id)
dir.create(output_dir, showWarnings = FALSE, recursive = TRUE)

cat(sprintf("Scenario: %s\n", scenario_id))
cat(sprintf("Input: %s\n", input_pattern))
cat(sprintf("Output: %s\n", output_dir))

# Periods for mean BI95 contours
period_years <- list(
  "1980-1989" = 1980:1989,
  "1990-1999" = 1990:1999,
  "2000-2009" = 2000:2009,
  "2010-2019" = 2010:2019,
  "2020-2024" = 2020:2024
)

# Output filenames
TAG   <- run_tag
TAG_U <- toupper(run_tag)

f_annual   <- function(yr) file.path(output_dir, sprintf("annual_%s_%d.tif", TAG, yr))
f_period   <- function(p)  file.path(output_dir, sprintf("period_mean_%s_%s.tif", TAG, p))
f_vocc     <- function(v)  file.path(output_dir, sprintf("VoCC_%s_%s.tif", TAG_U, v))
f_ts       <- file.path(output_dir, sprintf("ts_annual_%s.csv", TAG))
f_isopleth <- file.path(output_dir, sprintf("isopleths_%s_bi_%.0f.gpkg", TAG, TARGET_BI))
f_arrows   <- file.path(output_dir, sprintf("arrows_vocc_%s.csv", TAG))
f_iso_lon  <- file.path(output_dir, sprintf("iso_lon_%s.csv", TAG))
f_summary  <- file.path(output_dir, sprintf("vocc_summary_%s.csv", TAG))

write.csv(
  data.frame(
    scenario_id = scenario_id,
    input_dir = input_dir,
    input_pattern = input_pattern,
    run_tag = run_tag,
    years = sprintf("%d-%d", min(years), max(years)),
    target_bi = TARGET_BI,
    gradient_perturbation = "none",
    gradient_min_BI_km = gradient_min,
    stringsAsFactors = FALSE
  ),
  file.path(output_dir, "scenario_info.csv"),
  row.names = FALSE
)

# Study area

eco_shp <- st_read(shp_path, quiet = TRUE) |>
  st_make_valid() |>
  st_transform(5070)

study_area_union <- st_union(eco_shp) |> st_make_valid()
study_area_v     <- vect(study_area_union)

cat(sprintf("Study area: %d features, %s\n",
            nrow(eco_shp),
            crs(study_area_v, describe = TRUE)$name))

# VoCC expects a RasterStack.
multi_to_rstack <- function(terra_rast) {
  lyrs <- vector("list", nlyr(terra_rast))
  for (i in seq_len(nlyr(terra_rast)))
    lyrs[[i]] <- raster::raster(terra_rast[[i]])
  raster::stack(lyrs)
}

# Estimate trends and gradients on the EPSG:5070 grid.
calc_vocc <- function(data_srast, th, grad_min, vel_cap, label = "") {

  r_stack <- multi_to_rstack(data_srast)

  cat(sprintf("[%s] Estimating the BI95 trend using ordinary least squares (OLS)\n", label))
  tr <- tempTrend(r_stack, th = th)

  cat(sprintf(
    "[%s] Computing the gradient of mean BI95\n",
    label
  ))
  clim   <- app(data_srast, fun = "mean", na.rm = TRUE)
  clim_r <- raster::stack(raster::raster(clim))
  sg          <- spatGrad(clim_r, projected = TRUE)

  trend_t <- rast(tr$slpTrends)
  grad_raw <- rast(sg$Grad) * 1000  # Convert BI/m to BI/km.
  ang_t   <- rast(sg$Ang)

  # Velocity is undefined where the spatial gradient is zero.
  n_low_gradient <- sum(
    values(grad_raw) <= grad_min,
    na.rm = TRUE
  )
  grad_t <- ifel(
    !is.finite(grad_raw) | grad_raw <= grad_min,
    NA,
    grad_raw
  )
  ang_t <- ifel(is.na(grad_t), NA, ang_t)
  cat(sprintf(
    "[%s] Gradient <= %.6f BI/km: %d cells\n",
    label, grad_min, n_low_gradient
  ))

  voccMag <- trend_t / grad_t       # km/yr
  voccAng <- ifel(trend_t > 0, (ang_t + 180) %% 360, ang_t)

  n_total   <- sum(!is.na(values(voccMag)))
  n_extreme <- sum(abs(values(voccMag)) > vel_cap, na.rm = TRUE)
  cat(sprintf("[%s] Applied limit of %d km/yr: excluded %d of %d cells (%.2f%%)\n",
              label, vel_cap, n_extreme, n_total, n_extreme / n_total * 100))

  voccMag <- ifel(abs(voccMag) > vel_cap, NA, voccMag)
  voccAng <- ifel(is.na(voccMag), NA, voccAng)

  list(velocity   = voccMag,
       angle      = voccAng,
       orig_angle = ang_t,
       trend      = trend_t,
       gradient   = grad_t)
}

clip_and_save <- function(r, mask_vect, filename, layer_name = "") {
  r_clip <- mask(crop(r, mask_vect), mask_vect)
  if (layer_name != "") names(r_clip) <- layer_name
  if (file.exists(filename)) file.remove(filename)
  writeRaster(r_clip, filename = filename, overwrite = TRUE)
  cat(sprintf("Saved %s\n", basename(filename)))
  invisible(r_clip)
}

# Annual BI95
cat("Computing annual BI95\n")
t0 <- Sys.time()

annual_p95_list <- list()
master_ref      <- NULL
if (is_factual) {
  period_stack    <- setNames(vector("list", length(period_years)), names(period_years))
  ts_df           <- data.frame(year     = integer(),
                                 mean_p95 = numeric())
}

for (i in seq_along(years)) {
  yr        <- years[i]
  file_path <- inputs[i]

  # Calculate the percentile on the native grid before resampling.
  daily_r  <- rast(file_path, subds = input_subds)
  p95_lyr  <- app(daily_r, fun = function(x) quantile(x, pctl, na.rm = TRUE))

  # Use the first year as the reference grid.
  p95_proj <- project(p95_lyr, target_crs, method = "bilinear")
  if (is.null(master_ref)) {
    master_ref <- p95_proj
  } else {
    p95_proj <- resample(p95_proj, master_ref, method = "bilinear")
  }

  p95_masked <- mask(crop(p95_proj, study_area_v), study_area_v)

  if (!any(is.finite(values(p95_masked)))) {
    stop("No finite BI95 cells after projection and masking for ", yr,
         ". Check the input, study boundary and PROJ configuration.")
  }

  if (is_factual) {
    writeRaster(p95_masked, f_annual(yr), overwrite = TRUE)

    mean_all    <- global(p95_masked, "mean", na.rm = TRUE)[1, 1]
    ts_df <- rbind(ts_df, data.frame(
      year     = yr,
      mean_p95 = mean_all
    ))

    for (p_name in names(period_years))
      if (yr %in% period_years[[p_name]])
        period_stack[[p_name]] <- c(period_stack[[p_name]], list(p95_masked))
  }

  annual_p95_list[[as.character(yr)]] <- p95_masked

  if (yr %% 5 == 0) cat(sprintf("Processed through %d\n", yr))
}

cat(sprintf("Annual BI95: %.1f min\n", difftime(Sys.time(), t0, units = "mins")))

if (is_factual) {
  write.csv(ts_df, f_ts, row.names = FALSE)
  cat(sprintf("Saved %s\n", basename(f_ts)))
}

stack_p95 <- rast(annual_p95_list)
cat(sprintf("Annual stack: %d layers, %s\n",
            nlyr(stack_p95), crs(stack_p95, describe = TRUE)$name))

if (is_factual) {
  # Period means
  cat("Computing period means\n")

  for (p_name in names(period_years)) {
    stk <- period_stack[[p_name]]
    if (length(stk) == 0) next
    r_mean <- mean(rast(stk), na.rm = TRUE)
    out_fn <- f_period(gsub("-", "_", p_name))
    writeRaster(r_mean, out_fn, overwrite = TRUE)
    cat(sprintf("Saved %s\n", basename(out_fn)))
  }

  # Contours of period means
  cat(sprintf("Extracting BI = %.0f contours\n", TARGET_BI))

  contour_list <- list()

  for (p_name in names(period_years)) {
    fn <- f_period(gsub("-", "_", p_name))
    if (!file.exists(fn)) next
    r_mean <- rast(fn)
    if (global(r_mean, "max", na.rm = TRUE)[1, 1] < TARGET_BI) next

    ct <- as.contour(r_mean, levels = TARGET_BI)
    if (is.null(ct) || nrow(ct) == 0) next

    ct_sf        <- st_as_sf(ct)
    ct_sf$Period <- p_name
    ct_clip      <- suppressWarnings(st_intersection(ct_sf, study_area_union))
    if (nrow(ct_clip) > 0) {
      contour_list[[p_name]] <- ct_clip
      cat(sprintf("  %s\n", p_name))
    }
  }

  if (length(contour_list) > 0) {
    gpkg_fn <- f_isopleth
    st_write(do.call(rbind, contour_list), gpkg_fn, delete_dsn = TRUE, quiet = TRUE)
    cat(sprintf("Saved %s\n", basename(gpkg_fn)))
  }
}

# Climate velocity
cat("Computing climate velocity\n")
t1 <- Sys.time()

vocc_p95 <- calc_vocc(
  stack_p95,
  th_years,
  gradient_min,
  velocity_cap,
  "P95"
)

cat(sprintf("Velocity calculation: %.1f min\n", difftime(Sys.time(), t1, units = "mins")))

# Velocity rasters
cat("Writing velocity rasters\n")

clip_and_save(vocc_p95$trend,      study_area_v, f_vocc("Trend"),     "Trend_BI_yr")
clip_and_save(vocc_p95$gradient,   study_area_v, f_vocc("Gradient"),  "Gradient_BI_km")
clip_and_save(vocc_p95$velocity,   study_area_v, f_vocc("Velocity"),  "Velocity_km_yr")
clip_and_save(vocc_p95$angle,      study_area_v, f_vocc("Angle"),     "Angle_deg")
clip_and_save(vocc_p95$orig_angle, study_area_v, f_vocc("OrigAngle"), "OrigAngle_deg")

# Bearings already account for the trend sign. Resolve the speed from north, clockwise.
r_velo_component  <- rast(f_vocc("Velocity"))
r_angle_component <- rast(f_vocc("Angle"))
speed_component   <- abs(r_velo_component)
angle_component   <- r_angle_component * pi / 180

r_eastward  <- speed_component * sin(angle_component)
r_northward <- speed_component * cos(angle_component)
names(r_eastward)  <- "Eastward_velocity_km_yr"
names(r_northward) <- "Northward_velocity_km_yr"

writeRaster(r_eastward,  f_vocc("EastwardVelocity"),  overwrite = TRUE)
cat(sprintf("Saved: %s (east positive; west negative)\n",
            basename(f_vocc("EastwardVelocity"))))

if (is_factual) {
  # Map vectors
  cat("Aggregating velocity vectors\n")

  writeRaster(r_northward, f_vocc("NorthwardVelocity"), overwrite = TRUE)
  u_rast <- rast(f_vocc("EastwardVelocity"))
  v_rast <- rast(f_vocc("NorthwardVelocity"))

  # Average components over 10 x 10 cells for plotting.
  u_agg <- mask(aggregate(u_rast, fact = 10, fun = mean, na.rm = TRUE), study_area_v)
  v_agg <- mask(aggregate(v_rast, fact = 10, fun = mean, na.rm = TRUE), study_area_v)

  df_vec           <- as.data.frame(c(u_agg, v_agg), xy = TRUE)
  colnames(df_vec) <- c("x", "y", "u", "v")
  df_vec           <- df_vec[!is.na(df_vec$u) & !is.na(df_vec$v), ]

  write.csv(df_vec, f_arrows, row.names = FALSE)
  cat(sprintf("Saved %s (%d vectors, coordinates in m, velocity in km/yr)\n",
              basename(f_arrows), nrow(df_vec)))

  # Annual contour longitudes
  cat("Computing annual contour longitudes\n")

  iso_q50_lon <- rep(NA_real_, length(years))
  iso_q75_lon <- rep(NA_real_, length(years))
  iso_q90_lon <- rep(NA_real_, length(years))

  for (i in seq_along(years)) {
    yr <- years[i]
    fp <- f_annual(yr)
    if (!file.exists(fp)) next

    r  <- rast(fp)
    cl <- as.contour(r, levels = TARGET_BI)
    if (is.null(cl) || nrow(cl) == 0) next

    cl_sf  <- st_as_sf(cl)
    cl_sgp <- suppressWarnings(st_intersection(cl_sf, study_area_union)) |>
      st_collection_extract("LINESTRING")
    if (nrow(cl_sgp) > 0) {
      # Compute longitude quantiles in WGS84.
      cl_wgs         <- st_transform(cl_sgp, 4326)
      coords         <- st_coordinates(cl_wgs)
      iso_q50_lon[i] <- quantile(coords[, "X"], probs = 0.50, na.rm = TRUE)
      iso_q75_lon[i] <- quantile(coords[, "X"], probs = 0.75, na.rm = TRUE)
      iso_q90_lon[i] <- quantile(coords[, "X"], probs = 0.90, na.rm = TRUE)
    }
  }

  iso_ts <- data.frame(year       = years,
                       iso_q50_lon = iso_q50_lon,
                       iso_q75_lon = iso_q75_lon,
                       iso_q90_lon = iso_q90_lon)
  write.csv(iso_ts, f_iso_lon, row.names = FALSE)
  cat(sprintf("Saved %s (Q50, Q75 and Q90 in degrees longitude)\n", basename(f_iso_lon)))
}

# Regional summary
cat("Regional summary\n")

v      <- values(mask(crop(vocc_p95$velocity, study_area_v), study_area_v), na.rm = TRUE)
east_vals  <- values(r_eastward,  na.rm = TRUE)
north_vals <- values(r_northward, na.rm = TRUE)

vocc_summary <- data.frame(
  scenario_id = scenario_id,
  n_valid = length(east_vals),
  mean_local_velocity_magnitude_km_yr = mean(abs(v), na.rm = TRUE),
  mean_eastward_velocity_km_yr = mean(east_vals, na.rm = TRUE),
  mean_northward_velocity_km_yr = mean(north_vals, na.rm = TRUE),
  stringsAsFactors = FALSE
)
write.csv(vocc_summary, f_summary, row.names = FALSE)
cat(sprintf("  Mean eastward velocity: %.3f km/yr (east positive; west negative)\n",
            vocc_summary$mean_eastward_velocity_km_yr))
cat(sprintf("  Saved regional velocity summary: %s\n", basename(f_summary)))

cat(sprintf("Elapsed time: %.1f min\n",
            difftime(Sys.time(), t0, units = "mins")))
