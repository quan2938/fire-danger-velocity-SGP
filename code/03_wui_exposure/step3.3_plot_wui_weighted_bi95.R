# Annual BI95 weighted by WUI polygon area (Figure S8).

.config <- if (file.exists("code/00_config.R")) "code/00_config.R" else "../00_config.R"
if (!file.exists(.config)) stop("Open FireVelocity.Rproj before running this script.")
source(.config, local = TRUE, chdir = TRUE, encoding = "UTF-8")

library(terra)
library(ggplot2)

if (!file.exists(wui_results)) stop("Run step 3.1 first.")
YEARS <- wui_years
if (.Platform$OS.type == "windows") windowsFonts(sans = windowsFont("Arial"))

poly <- readRDS(wui_results)[["60"]]
B <- values(read_wui_bi95())
Bp <- B[poly$cell, , drop = FALSE]
w <- poly$area_km2
ser <- sapply(seq_along(YEARS), function(j) {
  ok <- !is.na(Bp[, j])
  sum(w[ok] * Bp[ok, j]) / sum(w[ok])
})
d <- data.frame(year = YEARS, bi95 = ser)
fit <- lm(bi95 ~ year, d)
sl <- coef(fit)[2]
pv <- summary(fit)$coefficients[2, 4]

p <- ggplot(d, aes(year, bi95)) +
  geom_line(colour = "grey55", linewidth = 0.4) + geom_point(colour = "grey45", size = 0.9) +
  geom_smooth(method = "lm", formula = y ~ x, se = FALSE, colour = "#9E1F1F", linewidth = 0.8) +
  annotate("text", x = 1981, y = Inf, hjust = 0, vjust = 1.4, size = 2.6,
           label = sprintf("Trend = +%.2f yr\u207b\u00b9 | p %s", sl, ifelse(pv < 0.001, "< 0.001", sprintf("= %.3f", pv)))) +
  labs(x = NULL, y = expression("WUI-area-weighted mean BI"[95])) +
  theme_classic(base_size = 7.5, base_family = "sans") +
  theme(axis.line = element_line(linewidth = 0.4), axis.ticks = element_line(linewidth = 0.4))
ggsave(file.path(supp_dir, "FigureS8.png"), p, width = 90, height = 75, units = "mm", dpi = 600, bg = "white")
ggsave(file.path(supp_dir, "FigureS8.pdf"), p, width = 90, height = 75, units = "mm", device = cairo_pdf)
