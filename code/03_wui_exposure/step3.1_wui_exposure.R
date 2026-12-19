# WUI exposure by census year and fitted BI95 threshold crossing.

.config <- if (file.exists("code/00_config.R")) "code/00_config.R" else "../00_config.R"
if (!file.exists(.config)) stop("Open FireVelocity.Rproj before running this script.")
source(.config, local = TRUE, chdir = TRUE, encoding = "UTF-8")

library(terra)
library(sf)
library(dplyr)

if (!file.exists(wui_file)) stop("Missing WUI layer: ", wui_file)
annual <- read_wui_bi95()
ref_rast <- annual[[1]]
B_f <- values(annual)
CLS_LEVELS <- c("Baseline exposed", "Building into danger", "Concurrent", "Fire danger catching up")

# Fit a line only for cells with a complete annual series.
trend_arrival <- function(B, TH, years) {
  t   <- years
  tm  <- mean(t)
  out <- rep(NA_integer_, nrow(B))
  nvalid <- rowSums(!is.na(B))
  ym  <- rowMeans(B, na.rm = TRUE)
  Bc  <- sweep(B, 1, ym)
  Bc[is.na(Bc)] <- 0
  s   <- as.vector(Bc %*% (t - tm)) / sum((t - tm)^2)
  a   <- ym - s * tm
  fit0 <- a + s * t[1]
  ok  <- nvalid == length(t)
  i0  <- which(ok & fit0 > TH)
  out[i0] <- as.integer(t[1])
  ic  <- which(ok & fit0 <= TH & s > 0)
  tc  <- (TH - a[ic]) / s[ic]
  tc  <- ifelse(tc > max(t), NA_real_, pmax(ceiling(tc), t[1]))
  out[ic] <- as.integer(tc)
  out
}

# A crossing in the same census interval as WUI development is concurrent.
classify <- function(arr, first) {
  prev <- first - 10L
  cls <- ifelse(is.na(arr), NA_character_,
         ifelse(first == 1990L & arr <= 1990L, "Baseline exposed",
         ifelse(arr > first, "Fire danger catching up",
         ifelse(arr <= prev, "Building into danger", "Concurrent"))))
  factor(cls, levels = CLS_LEVELS)
}

# The first census reporting class 1 or 2 sets the WUI year.
wui_periods <- list(
  "1990" = "WUIFLAG199",
  "2000" = "WUIFLAG200",
  "2010" = "WUIFLAG201",
  "2020" = "WUIFLAG202"
)
wui_sf <- st_read(wui_file, quiet = TRUE) |> st_make_valid() |> st_transform(5070)

wui_sf <- wui_sf |>
  mutate(
    first_wui_yr = case_when(
      as.integer(as.character(.data[[wui_periods[["1990"]]]])) %in% c(1L, 2L) ~ 1990L,
      as.integer(as.character(.data[[wui_periods[["2000"]]]])) %in% c(1L, 2L) ~ 2000L,
      as.integer(as.character(.data[[wui_periods[["2010"]]]])) %in% c(1L, 2L) ~ 2010L,
      as.integer(as.character(.data[[wui_periods[["2020"]]]])) %in% c(1L, 2L) ~ 2020L,
      TRUE ~ NA_integer_
    )
  ) |>
  filter(!is.na(first_wui_yr))

wui_sf$area_km2 <- as.numeric(st_area(wui_sf)) / 1e6

# Cells outside the Step 1.1 mask have no BI95 observations.
xy <- crds(centroids(vect(wui_sf)))
cells <- cellFromXY(ref_rast, xy)
has_data <- rowSums(!is.na(B_f)) > 0
matched <- !is.na(cells) & has_data[cells]
unmatched_area <- sum(wui_sf$area_km2[!matched])
message(sprintf("Unmatched WUI polygons: %d (%.2f km2, %.2f%% of total WUI area)",
                sum(!matched), unmatched_area, 100 * unmatched_area / sum(wui_sf$area_km2)))
if (!any(matched)) stop("No WUI centroids matched the Step 1.1 grid.")
wui_sf <- wui_sf[matched, ]
wui_sf$grid_cell <- as.integer(cells[matched])

st_write(dplyr::select(wui_sf, first_wui_yr, grid_cell, area_km2), wui_polygons,
         delete_dsn = TRUE, quiet = TRUE)
poly0 <- st_drop_geometry(wui_sf) |>
  dplyr::select(area_km2, first_wui_yr, cell = grid_cell)
stopifnot(all(poly0$cell >= 1 & poly0$cell <= nrow(B_f)))

exposure <- list()
for (th in c(60, 58, 62)) {
  poly <- poly0
  arr_cell <- trend_arrival(B_f, th, wui_years)
  poly$arr <- arr_cell[poly$cell]
  poly$cls <- classify(poly$arr, poly$first_wui_yr)
  poly$eff <- ifelse(is.na(poly$arr), NA_integer_, pmax(poly$arr, poly$first_wui_yr))
  exposure[[as.character(th)]] <- poly
  area <- sum(poly$area_km2[!is.na(poly$arr)])
  message(sprintf("BI95 > %d: %.0f km2 (%.1f%%)", th, area, 100 * area / sum(poly$area_km2)))
}
saveRDS(exposure, wui_results)
