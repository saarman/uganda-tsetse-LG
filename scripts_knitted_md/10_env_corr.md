10 Local correlations between environmental predictors and connectivity
================
Norah Saarman
2026-12-10

- [Overview](#overview)
- [Inputs](#inputs)
- [Outputs (in `results_dir`)](#outputs-in-results_dir)
- [Setup](#setup)
- [1. Connectivity within suitable
  habitat](#1-connectivity-within-suitable-habitat)
- [2. Local correlations (not run on
  knit)](#2-local-correlations-not-run-on-knit)
- [3. Raw predictors (top) and local correlations
  (bottom)](#3-raw-predictors-top-and-local-correlations-bottom)

RStudio Configuration: - **R version:** R 4.4.0 (Geospatial packages) -
**Number of cores:** 4 (up to 32 available) - **Account:** saarman-np -
**Partition:** saarman-np (now auto allows multiple simultaneous jobs) -
**Memory per job:** 100G (cluster limit: 1000G total; avoid exceeding
half)

# Overview

Exploratory, post hoc maps of where selected environmental predictors
are locally associated with predicted genetic connectivity
(Supplementary Figure S8 / main-text Figure 6). For five
high-importance, relatively less-correlated predictors (BIO3, BIO4,
BIO7, BIO11S, BIO13), Pearson’s r between the predictor and predicted
connectivity is calculated in a 21 × 21-pixel sliding window.
Connectivity is the inverse of predicted CSE, scaled 0–1, within
suitable habitat (suitability \> 0.05). Positive values: locally, higher
predictor values coincide with higher predicted connectivity; negative
values: with lower connectivity. These are descriptive associations, not
tests of mechanism.

**Knitting never overwrites results.** The correlation calculation is
`eval = FALSE`; knitting reads the saved rasters. The publication figure
is written only if it does not exist yet.

# Inputs

- `results_dir/fullRF_CSE.tif` - projected CSE surface, from `05`
- `data_dir/FAO_fuscipes_2001.tif`, `data_dir/SDM_2018update.tif` -
  habitat suitability
- `data_dir/processed/env_stack.grd` - environmental stack, from `04`
- `data_dir/raw/UGA_adm0.shp`, `data_dir/raw/Uganda_lakes_shape.shp` -
  outlines for maps

# Outputs (in `results_dir`)

- `predictor_rasters_list.rds`, `cor_rasters_list.rds` - predictor and
  local-correlation rasters
- `figures_pub/Fig_env_raw_and_localcorr.png`

# Setup

``` r
library(raster)
library(sf)

project_dir <- "/uufs/chpc.utah.edu/common/home/saarman-group1/uganda-tsetse-LG"
data_dir    <- file.path(project_dir, "data")
raw_dir     <- file.path(data_dir, "raw")
results_dir <- file.path(project_dir, "results")
fig_dir     <- file.path(results_dir, "figures_pub")

top_vars    <- c("BIO3", "BIO4", "BIO7", "BIO11S", "BIO13")
window_size <- 21   # pixels per side of the sliding window

# diverging palette centred on zero (white), spanning the observed range
make_diverging_palette <- function(zmin, zmax, n = 100) {
  neg <- c("blue4", "deepskyblue3", "#8db4c9", "white")
  pos <- c("white", "gold", "darkorange", "#924532")
  if (is.na(zmin) || is.na(zmax)) return(list(cols = rep("white", n), zlim = c(0, 0)))
  if (zmin >= 0) return(list(cols = colorRampPalette(pos)(n), zlim = c(0, zmax)))
  if (zmax <= 0) return(list(cols = colorRampPalette(neg)(n), zlim = c(zmin, 0)))
  n_neg <- max(1, round(n * abs(zmin) / (abs(zmin) + abs(zmax))))
  list(cols = c(colorRampPalette(neg)(n_neg), colorRampPalette(pos)(max(1, n - n_neg))),
       zlim = c(zmin, zmax))
}
```

# 1. Connectivity within suitable habitat

``` r
cse_surface <- raster(file.path(results_dir, "fullRF_CSE.tif"))

# combined habitat suitability (maximum of the two layers)
fao    <- raster(file.path(data_dir, "FAO_fuscipes_2001.tif"))
update <- raster(file.path(data_dir, "SDM_2018update.tif"))
fao_crop    <- crop(fao, update)
update_crop <- crop(update, fao_crop)
sdm_raw <- max(resample(fao_crop, update_crop), update_crop, na.rm = TRUE)

# overlap, mask suitability <= 0.05, rescale 0-1
sdm <- crop(sdm_raw, cse_surface)
cse <- crop(cse_surface, sdm)
sdm[sdm <= 0.05] <- NA
sdm <- (sdm - cellStats(sdm, "min")) / (cellStats(sdm, "max") - cellStats(sdm, "min"))
cse <- mask(cse, sdm)

# connectivity = inverse of predicted CSE, scaled 0-1
conn <- 1 - (cse - cellStats(cse, "min")) / (cellStats(cse, "max") - cellStats(cse, "min"))

# ground size of the sliding window (for the figure caption)
km_per_degree <- 111.32
c(cell_km_NS = res(conn)[2] * km_per_degree,
  window_km_NS = window_size * res(conn)[2] * km_per_degree,
  window_km_EW_at_equator = window_size * res(conn)[1] * km_per_degree)
```

    ##              cell_km_NS            window_km_NS window_km_EW_at_equator 
    ##               0.9276667              19.4810000              19.4810000

# 2. Local correlations (not run on knit)

``` r
env <- stack(file.path(data_dir, "processed", "env_stack.grd"))

# selected predictors, aligned and masked to the connectivity surface
predictor_rasters <- lapply(setNames(top_vars, top_vars), function(v) {
  r <- crop(env[[v]], conn)
  if (!compareRaster(r, conn, extent = TRUE, rowcol = TRUE, crs = TRUE, res = TRUE,
                     stopiffalse = FALSE)) {
    r <- resample(r, conn, method = "bilinear")
  }
  mask(r, conn)
})

# local Pearson correlation with connectivity in a 21 x 21 window
cor_rasters <- lapply(predictor_rasters, function(pred) {
  r <- raster::corLocal(x = pred, y = conn, method = "pearson", ngb = window_size)
  mask(crop(r, conn), conn)
})

for (f in c("predictor_rasters_list.rds", "cor_rasters_list.rds")) {
  if (file.exists(file.path(results_dir, f))) stop("Exists, not overwritten: ", f)
}
saveRDS(predictor_rasters, file.path(results_dir, "predictor_rasters_list.rds"))
saveRDS(cor_rasters, file.path(results_dir, "cor_rasters_list.rds"))
```

# 3. Raw predictors (top) and local correlations (bottom)

``` r
predictor_rasters <- readRDS(file.path(results_dir, "predictor_rasters_list.rds"))
cor_rasters       <- readRDS(file.path(results_dir, "cor_rasters_list.rds"))

uganda <- st_read(file.path(raw_dir, "UGA_adm0.shp"), quiet = TRUE)
lakes  <- st_read(file.path(raw_dir, "Uganda_lakes_shape.shp"), quiet = TRUE)

pred_cols <- colorRampPalette(c("blue4", "deepskyblue3", "#8db4c9", "white",
                                "gold", "darkorange", "#924532"))(100)

draw_figure <- function() {
  par(mfrow = c(2, length(top_vars)), mar = c(1.5, 1.5, 2, 2.5), oma = c(0, 0, 2, 1))
  add_outlines <- function() {
    plot(st_geometry(lakes), col = "black", border = NA, add = TRUE)
    plot(st_geometry(uganda), border = "grey20", lwd = 0.3, add = TRUE)
  }
  # top row: raw predictor values
  for (v in top_vars) {
    plot(predictor_rasters[[v]], col = pred_cols, main = v, cex.main = 1.75,
         axes = FALSE, box = FALSE, smallplot = c(0.88, 0.90, 0.15, 0.85))
    add_outlines()
  }
  # bottom row: local correlation with connectivity
  for (v in top_vars) {
    vals <- values(cor_rasters[[v]])
    pal <- make_diverging_palette(min(vals, na.rm = TRUE), max(vals, na.rm = TRUE))
    plot(cor_rasters[[v]], col = pal$cols, zlim = pal$zlim, main = v, cex.main = 1.75,
         axes = FALSE, box = FALSE, smallplot = c(0.88, 0.90, 0.15, 0.85))
    add_outlines()
  }
}

draw_figure()
```

![](../figures/knitted_mds/10-figure-1.png)<!-- -->

``` r
fig_file <- file.path(fig_dir, "Fig_env_raw_and_localcorr.png")
if (!file.exists(fig_file)) {
  png(fig_file, width = 14, height = 5.6, units = "in", res = 600)
  draw_figure()
  dev.off()
}
```
