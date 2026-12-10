06 Iterative RF model and least-cost path updating
================
Norah Saarman
2026-12-10

- [Overview](#overview)
- [Inputs](#inputs)
- [Outputs (in `results_dir`; a new run writes to
  `results_dir/lcp_iterations/`)](#outputs-in-results_dir-a-new-run-writes-to-results_dirlcp_iterations)
- [Setup](#setup)
- [1. Environmental layers](#1-environmental-layers)
- [2. Starting paths](#2-starting-paths)
- [3. Helper functions](#3-helper-functions)
- [4. Iterate: extract, refit, predict, update paths (not run on knit;
  about 3
  hours)](#4-iterate-extract-refit-predict-update-paths-not-run-on-knit-about-3-hours)
- [5. Review iterations (Supplementary Figure
  S6)](#5-review-iterations-supplementary-figure-s6)
- [Conclusion](#conclusion)

RStudio Configuration: - **R version:** R 4.4.0 (Geospatial packages) -
**Number of cores:** 4 (up to 32 available) - **Account:** saarman-np -
**Partition:** saarman-np (now auto allows multiple simultaneous jobs) -
**Memory per job:** 100G (cluster limit: 1000G total; avoid exceeding
half)

# Overview

Tests whether the least-cost paths used to summarize the environment
should be updated iteratively (Supplementary Figure S6). Iteration 1
uses the lake-avoiding paths from `03`. Each later iteration builds new
least-cost paths across the previous iteration’s predicted surface,
re-extracts the environment along them, and refits the random forest.

**Knitting never overwrites results.** The iteration loop is
`eval = FALSE` (about 3 hours); the saved results are read on knit. When
run, the loop writes to `results_dir/lcp_iterations/` and stops if that
folder already exists.

# Inputs

- `../input/Gff_11loci_68sites_cse.csv` - pairwise CSE table with site
  coordinates
- `data_dir/processed/env_stack.grd` - environmental stack, from `04`
- `data_dir/processed/LC_paths.shp` - lake-avoiding least-cost paths,
  from `03` (iteration 1)

# Outputs (in `results_dir`; a new run writes to `results_dir/lcp_iterations/`)

- `Gff_cse_envCostPaths_iter{1-10}.csv` - environmental summaries along
  each iteration’s paths
- `rf_mean_full_tuned_iter{1-10}.rds` - random forest for each iteration
- `fullRF_CSE_iter{1-10}.tif` - predicted surface for each iteration
  (lakes set to the maximum value)
- `LC_paths_iter{2-10}.shp` - updated paths
- `iterative_rf_summary.csv` - performance and surface change per
  iteration
- `LCP_iterations_fig.pdf` - Supplementary Figure S6

# Setup

``` r
library(randomForest)
library(raster)
library(sf)
library(sp)
library(gdistance)
library(dplyr)
library(foreach)
library(doParallel)
```

``` r
# directories
data_dir    <- "/uufs/chpc.utah.edu/common/home/saarman-group1/uganda-tsetse-LG/data"
input_dir   <- "../input"
results_dir <- "/uufs/chpc.utah.edu/common/home/saarman-group1/uganda-tsetse-LG/results"
iter_dir    <- file.path(results_dir, "lcp_iterations")

# site pairs with coordinates and CSE; 50-KB excluded as in all analyses
G.table <- read.csv(file.path(input_dir, "Gff_11loci_68sites_cse.csv")) %>%
  filter(Var1 != "50-KB", Var2 != "50-KB") %>%
  mutate(id = paste(Var1, Var2, sep = "_"))

crs_geo <- "+proj=longlat +datum=WGS84 +no_defs"
n_iter  <- 10
n_cores <- 4

# sampling density held at its mean for projection (same value as in 05)
samp_mean <- 1.027064e-11
```

# 1. Environmental layers

``` r
# full stack from 04: climate, alt, slope, rivers, sampling, lakes, pix_dist
envstack <- stack(file.path(data_dir, "processed", "env_stack.grd"))

# layers summarized along paths, and the uniform layer for path length
env        <- dropLayer(envstack, "pix_dist")
geo_dist   <- envstack[["pix_dist"]]
lakeRaster <- envstack[["lakes"]]

# for projection, hold sampling density at its mean
envstack$samp_20km <- samp_mean

names(envstack)
```

    ##  [1] "BIO1"      "BIO2"      "BIO3"      "BIO4"      "BIO5"      "BIO6"     
    ##  [7] "BIO7"      "BIO8S"     "BIO9S"     "BIO10S"    "BIO11S"    "BIO12"    
    ## [13] "BIO13"     "BIO14"     "BIO15"     "BIO16S"    "BIO17S"    "BIO18S"   
    ## [19] "BIO19S"    "alt"       "slope"     "riv_3km"   "samp_20km" "lakes"    
    ## [25] "pix_dist"

# 2. Starting paths

Iteration 1 uses the lake-avoiding least-cost paths from `03`, in the
same order as `G.table`.

``` r
current_lines_sf <- st_read(file.path(data_dir, "processed", "LC_paths.shp"), quiet = TRUE) %>%
  filter(id %in% G.table$id) %>%
  slice(match(G.table$id, id)) %>%
  st_transform(crs = st_crs(crs_geo))

stopifnot(nrow(G.table) == nrow(current_lines_sf))
```

# 3. Helper functions

``` r
get_mode <- function(x) {
  ux <- unique(x[!is.na(x)])
  ux[which.max(tabulate(match(x, ux)))]
}

# mean, median, mode of each env layer along each path, plus path length
extract_env_along_paths <- function(lines_sf, env, geo_dist, pair_table, n_cores = 4) {
  lines_sp <- as(lines_sf, "Spatial")

  cl <- makeCluster(n_cores)
  registerDoParallel(cl)
  clusterExport(cl, "get_mode", envir = environment())

  env_summ <- foreach(i = seq_len(length(lines_sp)), .combine = rbind, .packages = "raster") %dopar% {
    vals <- extract(env, lines_sp[i, ])[[1]]
    data.frame(t(c(colMeans(vals, na.rm = TRUE),
                   apply(vals, 2, median, na.rm = TRUE),
                   apply(vals, 2, get_mode))))
  }

  pix_dist <- foreach(i = seq_len(length(lines_sp)), .combine = c, .packages = "raster") %dopar% {
    sum(extract(geo_dist, lines_sp[i, ])[[1]], na.rm = TRUE)
  }

  stopCluster(cl)

  colnames(env_summ) <- c(paste0(names(env), "_mean"),
                          paste0(names(env), "_median"),
                          paste0(names(env), "_mode"))
  cbind(pair_table, pix_dist = pix_dist, env_summ)
}

# random forest on mean predictors, tuned as in 05
fit_rf_mean_model <- function(path_table, ntree = 500, seed = 1234) {
  predictor_vars <- c(
    paste0("BIO", 1:7, "_mean"), paste0("BIO", 8:11, "S_mean"),
    paste0("BIO", 12:15, "_mean"), paste0("BIO", 16:19, "S_mean"),
    "slope_mean", "alt_mean", "lakes_mean", "riv_3km_mean",
    "samp_20km_mean", "pix_dist"
  )
  d <- path_table[, c("CSEdistance", predictor_vars)]
  names(d) <- gsub("_mean$", "", names(d))

  set.seed(seed)
  tuneRF(x = d[, -1], y = d$CSEdistance,
         ntreeTry = ntree, stepFactor = 1.5, improve = 0.01,
         trace = TRUE, plot = FALSE, doBest = TRUE, importance = TRUE)
}

# least-cost paths across a predicted surface (resistance = predicted CSE).
# Note: 8 directions here (03 and the spatial evaluation in 07 use 16).
make_lcp_paths_from_surface <- function(pair_table, cost_raster, crs_string) {
  cost_raster[cost_raster <= 0] <- NA
  tr <- geoCorrection(transition(1 / cost_raster, transitionFunction = mean, directions = 8),
                      type = "c")

  path_sf_list <- lapply(seq_len(nrow(pair_table)), function(i) {
    if (i %% 50 == 0) cat("building path", i, "of", nrow(pair_table), "\n")
    pt1 <- SpatialPoints(matrix(c(pair_table$long1[i], pair_table$lat1[i]), ncol = 2), proj4string = CRS(crs_string))
    pt2 <- SpatialPoints(matrix(c(pair_table$long2[i], pair_table$lat2[i]), ncol = 2), proj4string = CRS(crs_string))
    sf_i <- st_as_sf(shortestPath(tr, pt1, pt2, output = "SpatialLines"))
    sf_i$id   <- pair_table$id[i]
    sf_i$Var1 <- pair_table$Var1[i]
    sf_i$Var2 <- pair_table$Var2[i]
    st_crs(sf_i) <- 4326
    sf_i
  })
  do.call(rbind, path_sf_list)
}

mean_abs_raster_change <- function(r1, r2) {
  cellStats(abs(r1 - r2), stat = "mean", na.rm = TRUE)
}
```

# 4. Iterate: extract, refit, predict, update paths (not run on knit; about 3 hours)

``` r
if (dir.exists(iter_dir)) stop("Exists, not overwritten: ", iter_dir)
dir.create(iter_dir)

iter_summary <- data.frame()
pred_prev <- NULL

for (iter in seq_len(n_iter)) {
  cat("\n---- Iteration", iter, "of", n_iter, "----\n")

  # 1. environment along current paths
  path_table <- extract_env_along_paths(current_lines_sf, env, geo_dist, G.table, n_cores)
  write.csv(path_table, file.path(iter_dir, paste0("Gff_cse_envCostPaths_iter", iter, ".csv")), row.names = FALSE)

  # 2. refit random forest
  rf_model <- fit_rf_mean_model(path_table, ntree = 500, seed = 1000 + iter)
  saveRDS(rf_model, file.path(iter_dir, paste0("rf_mean_full_tuned_iter", iter, ".rds")))

  # 3. predict surface; lakes set to the maximum predicted value before path updating
  pred_raster <- predict(envstack, rf_model, type = "response")
  pred_raster[lakeRaster[] == 1] <- max(values(pred_raster), na.rm = TRUE)
  writeRaster(pred_raster, file.path(iter_dir, paste0("fullRF_CSE_iter", iter, ".tif")), format = "GTiff")

  # 4. change from previous iteration
  raster_change <- if (is.null(pred_prev)) NA_real_ else mean_abs_raster_change(pred_raster, pred_prev)

  # 5. record
  iter_summary <- rbind(iter_summary, data.frame(
    iteration = iter,
    oob_mse = rf_model$mse[rf_model$ntree],
    percent_var_explained = rf_model$rsq[rf_model$ntree] * 100,
    mean_raster_change = raster_change
  ))
  write.csv(iter_summary, file.path(iter_dir, "iterative_rf_summary.csv"), row.names = FALSE)

  # 6. new paths for the next iteration
  if (iter < n_iter) {
    current_lines_sf <- make_lcp_paths_from_surface(G.table, pred_raster, crs_geo)
    st_write(current_lines_sf, file.path(iter_dir, paste0("LC_paths_iter", iter + 1, ".shp")), quiet = TRUE)
  }

  pred_prev <- pred_raster
}
```

# 5. Review iterations (Supplementary Figure S6)

``` r
summary_file <- file.path(iter_dir, "iterative_rf_summary.csv")
fig_dir <- iter_dir
if (!file.exists(summary_file)) {
  # saved results in results_dir
  summary_file <- file.path(results_dir, "iterative_rf_summary.csv")
  fig_dir <- NULL
}
iter_summary <- read.csv(summary_file)
iter_summary
```

    ##    iteration     oob_mse percent_var_explained mean_raster_change
    ## 1          1 0.001090570              87.03433                 NA
    ## 2          2 0.001162523              86.17889        0.017349694
    ## 3          3 0.001150685              86.31963        0.005910608
    ## 4          4 0.001155577              86.26147        0.004137340
    ## 5          5 0.001128182              86.58716        0.005538508
    ## 6          6 0.001166447              86.13224        0.006125812
    ## 7          7 0.001163838              86.16326        0.003768425
    ## 8          8 0.001188206              85.87355        0.005172072
    ## 9          9 0.001145882              86.37674        0.004712757
    ## 10        10 0.001139056              86.45789        0.005888359

``` r
plot_iterations <- function(s) {
  par(mfrow = c(1, 3), mar = c(4, 4, 2, 1))
  plot(s$iteration, s$percent_var_explained, type = "b", xlab = "Iteration", ylab = "% Variance Explained")
  mtext("(a)", side = 3, adj = 0, line = 0.5, font = 2)
  plot(s$iteration, s$oob_mse, type = "b", xlab = "Iteration", ylab = "OOB MSE")
  mtext("(b)", side = 3, adj = 0, line = 0.5, font = 2)
  plot(s$iteration, s$mean_raster_change, type = "b", xlab = "Iteration", ylab = "Mean absolute raster change")
  mtext("(c)", side = 3, adj = 0, line = 0.5, font = 2)
  par(mfrow = c(1, 1))
}

plot_iterations(iter_summary)
```

![](../figures/knitted_mds/06-review-summary-1.png)<!-- -->

``` r
# save the figure for the new run (only once)
if (!is.null(fig_dir)) {
  fig_file <- file.path(fig_dir, "LCP_iterations_fig.pdf")
  if (!file.exists(fig_file)) {
    pdf(fig_file, width = 7, height = 3)
    plot_iterations(iter_summary)
    dev.off()
  }
}
```

# Conclusion

Iterative updating of least-cost paths based on model-predicted
resistance surfaces changed model performance and predicted connectivity
very little, so the initial lake-constrained paths were retained. The
iterations add about 10 times the computation and considerable
methodological complexity for no gain in performance and no major shift
in the inferred surface.
