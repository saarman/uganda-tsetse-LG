07 Spatial evaluation of predicted surfaces along least-cost paths
================
Norah Saarman
2026-12-11

- [Overview](#overview)
- [Inputs](#inputs)
- [Outputs (in `results_dir`)](#outputs-in-results_dir)
- [Setup](#setup)
- [Functions](#functions)
- [1. Response formulations and spatial summaries (Supplementary Table
  S4)](#1-response-formulations-and-spatial-summaries-supplementary-table-s4)
  - [Run (not run on knit; several hours per surface, mostly
    CBER)](#run-not-run-on-knit-several-hours-per-surface-mostly-cber)
  - [Results](#results)
- [2. Projection scale (Supplementary Figure
  S5a–c)](#2-projection-scale-supplementary-figure-s5ac)
  - [Run (not run on knit)](#run-not-run-on-knit)
  - [Results](#results-1)
- [3. Lake resistance (Supplementary Figure
  S5d–f)](#3-lake-resistance-supplementary-figure-s5df)
  - [Run (not run on knit)](#run-not-run-on-knit-1)
  - [Results](#results-2)
- [Supplementary Figure S5](#supplementary-figure-s5)
- [4. Surfaces without sampling density, and from linearized
  FST](#4-surfaces-without-sampling-density-and-from-linearized-fst)
  - [Run (not run on knit)](#run-not-run-on-knit-2)
  - [Results](#results-3)

RStudio Configuration: - **R version:** R 4.4.0 (Geospatial packages) -
**Number of cores:** 4 (up to 32 available) - **Account:** saarman-np -
**Partition:** saarman-np (now auto allows multiple simultaneous jobs) -
**Memory per job:** 100G (cluster limit: 1000G total; avoid exceeding
half)

# Overview

How well does a predicted surface recover observed genetic distance
between site pairs? Each surface is treated as resistance; least-cost
paths are built across it between every site pair, and the surface is
summarized along each path (mean or sum), or circuit-based effective
resistance (CBER) is computed. The summary is compared with observed CSE
across the 1,091 modelled pairs.

One function, `evaluate_surface()`, does this for every analysis:

1.  Response formulations and spatial summaries (Supplementary Table
    S4): raw CSE, IBD residuals and CSE per km surfaces (from `05`),
    each summarized by LCP mean, LCP sum and CBER
2.  Projection scale (Supplementary Figure S5a–c): the final model
    projected with path length fixed at 1–100 km
3.  Lake resistance (Supplementary Figure S5d–f): lakes set to 0.5–2
    times the maximum predicted resistance
4.  Surfaces from the model without sampling density, and from the
    linearized FST model (from `05`)

**Metrics.** Predictions are linearly calibrated to observed values; R²,
MSE, RMSE and MAE use the calibrated predictions. Pearson and Spearman
correlations use the raw predictions. All metrics are computed on knit
from the saved pairwise predictions, in the same way for every analysis.

**Knitting never recomputes or overwrites results.** The evaluation runs
(hours each) are `eval = FALSE`; knitting reads their saved pairwise
outputs, computes the metrics (fast) and writes the summary tables and
Fig. S5 only if they do not exist yet. A run stops rather than overwrite
existing files.

# Inputs

- `../input/Gff_cse_envCostPaths.csv` - site pairs, coordinates,
  observed CSE
- `../input/Gff_FST_linearized.csv` - linearized FST, from `01` (section
  4 only)
- `data_dir/processed/lake_binary.tif` - lake mask, from `02`
- `data_dir/processed/env_stack.grd` - environmental stack, from `04`
  (projection scale only)
- `results_dir/rf_mean_full_tuned.rds` - final model, from `05`
  (projection scale only)
- `results_dir/fullRF_CSE.tif`, `fullRF_residuals.tif`,
  `fullRF_rate.tif`, `fullRF_CSE_nosamp.tif`, `fullRF_FSTlin.tif` -
  predicted surfaces, from `05`

# Outputs (in `results_dir`)

- `spatial_eval_{rawCSE,residuals,rate,nosamp,FSTlin}_predictions.rds` -
  pairwise observed and predicted values
- `least_cost_paths/LC_paths_fullRF_{surface}.shp` - least-cost paths
  across each surface
- `projection_screening_LCPsum/eval_results_LCPsum_{k}km.csv` - pairwise
  results by projection scale
- `lake_resistance_screening_LCPsum/eval_results_lake_{m}x.csv` -
  pairwise results by lake resistance
- `TableS4_S6_spatial_eval_response_by_method.csv` - Tables S4 and S6
  (response formulation × spatial summary)
- `spatial_eval_final_nosamp_FSTlin.csv` - spatial evaluation of the
  final, no-sampling-density and FST surfaces
- `figures_pub/FigS5_spatial_sensitivity.pdf` - Supplementary Figure S5

# Setup

``` r
library(raster)
library(gdistance)
library(sf)
library(sp)
library(dplyr)
library(ggplot2)
library(foreach)
library(doParallel)
library(randomForest)
```

``` r
# directories
data_dir    <- "/uufs/chpc.utah.edu/common/home/saarman-group1/uganda-tsetse-LG/data"
input_dir   <- "../input"
results_dir <- "/uufs/chpc.utah.edu/common/home/saarman-group1/uganda-tsetse-LG/results"

crs_geo <- 4326
n_cores <- 16

# within-cluster site pairs; 50-KB excluded as in all analyses
site_pairs <- read.csv(file.path(input_dir, "Gff_cse_envCostPaths.csv")) %>%
  filter(Var1 != "50-KB", Var2 != "50-KB", Pop1_cluster == Pop2_cluster) %>%
  mutate(id = paste(Var1, Var2, sep = "_"), CSE = CSEdistance)

# unique site coordinates
sites_coords <- bind_rows(
  site_pairs %>% dplyr::select(Site = Var1, lon = long1, lat = lat1),
  site_pairs %>% dplyr::select(Site = Var2, lon = long2, lat = lat2)
) %>% distinct()

site_pairs <- site_pairs %>% dplyr::select(Var1, Var2, id, CSE)
nrow(site_pairs)   # 1091
```

    ## [1] 1091

``` r
lake_mask <- raster(file.path(data_dir, "processed", "lake_binary.tif"))

# sampling density held at its mean for projection (same value as in 05)
samp_mean <- 1.027064e-11
```

# Functions

``` r
# fail instead of overwriting
check_new <- function(file) {
  if (file.exists(file)) stop("Exists, not overwritten: ", file, call. = FALSE)
  file
}

# Least-cost paths (and optionally CBER) across a surface treated as resistance.
# Lake cells are set to lake_mult times the surface's maximum value.
# Returns site_pairs with LCP_mean, LCP_sum (and CBER), plus the paths.
evaluate_surface <- function(surface, lake_mult = 1, cber = FALSE, n_cores = 16,
                             pairs = site_pairs, coords = sites_coords, lakes = lake_mask) {
  # lakes: traversable but costly
  if (!compareRaster(surface, lakes, extent = TRUE, rowcol = TRUE, crs = TRUE,
                     res = TRUE, stopiffalse = FALSE)) {
    lakes <- projectRaster(lakes, surface, method = "ngb")
  }
  surface[lakes[] == 1] <- lake_mult * max(values(surface), na.rm = TRUE)

  # sites in raster CRS
  sites_sp <- as(st_transform(st_as_sf(coords, coords = c("lon", "lat"), crs = crs_geo),
                              crs(surface)), "Spatial")
  site_index <- setNames(seq_len(nrow(coords)), coords$Site)

  # resistance -> conductance; 16 directions
  resistance <- surface
  resistance[resistance <= 0] <- min(values(resistance)[values(resistance) > 0], na.rm = TRUE)
  tr <- transition(1 / resistance, transitionFunction = mean, directions = 16)
  tr_lcp <- geoCorrection(tr, type = "c")

  # least-cost paths in parallel
  cl <- makeCluster(n_cores)
  registerDoParallel(cl)
  paths_list <- foreach(k = seq_len(nrow(pairs)),
                        .packages = c("gdistance", "sp", "sf"),
                        .export = c("pairs", "site_index", "sites_sp", "tr_lcp")) %dopar% {
    i <- site_index[pairs$Var1[k]]
    j <- site_index[pairs$Var2[k]]
    path <- tryCatch(shortestPath(tr_lcp, sites_sp[i, ], sites_sp[j, ], output = "SpatialLines"),
                     error = function(e) NULL)
    if (is.null(path)) return(NULL)
    p <- st_as_sf(path)
    p$id <- pairs$id[k]
    p
  }
  stopCluster(cl)
  paths_sf <- do.call(rbind, paths_list[!sapply(paths_list, is.null)])
  st_crs(paths_sf) <- st_crs(surface)

  # summarize the surface along each path
  vals <- raster::extract(surface, as(paths_sf, "Spatial"))
  out <- pairs %>% left_join(data.frame(
    id       = paths_sf$id,
    LCP_mean = sapply(vals, function(x) if (is.null(x) || all(is.na(x))) NA_real_ else mean(x, na.rm = TRUE)),
    LCP_sum  = sapply(vals, function(x) if (is.null(x) || all(is.na(x))) NA_real_ else sum(x, na.rm = TRUE))
  ), by = "id")

  # circuit-based effective resistance (commute distance)
  if (cber) {
    tr_cber <- geoCorrection(tr, type = "r")
    cl <- parallel::makeForkCluster(n_cores)
    registerDoParallel(cl)
    cber_vals <- foreach(k = seq_len(nrow(pairs)), .combine = c,
                         .packages = c("gdistance", "sp")) %dopar% {
      i <- site_index[pairs$Var1[k]]
      j <- site_index[pairs$Var2[k]]
      as.numeric(commuteDistance(tr_cber, sites_sp[c(i, j), ]))[1]
    }
    stopCluster(cl)
    out$CBER <- cber_vals
  }

  list(results = out, paths = st_transform(paths_sf, crs_geo))
}

# linear calibration of predictions to observed values
calibrate_pred <- function(obs, pred) {
  keep <- complete.cases(obs, pred)
  fit <- lm(obs ~ pred, data = data.frame(obs = obs[keep], pred = pred[keep]))
  out <- rep(NA_real_, length(obs))
  out[keep] <- predict(fit, newdata = data.frame(pred = pred[keep]))
  out
}

# R2 and errors on calibrated predictions; correlations on raw predictions
calc_metrics <- function(obs, pred) {
  pred_cal <- calibrate_pred(obs, pred)
  keep <- complete.cases(obs, pred, pred_cal)
  obs <- obs[keep]; pred <- pred[keep]; pred_cal <- pred_cal[keep]
  data.frame(
    n        = length(obs),
    RSQ      = 1 - sum((obs - pred_cal)^2) / sum((obs - mean(obs))^2),
    MSE      = mean((obs - pred_cal)^2),
    RMSE     = sqrt(mean((obs - pred_cal)^2)),
    MAE      = mean(abs(obs - pred_cal)),
    Pearson  = cor(obs, pred),
    Spearman = cor(obs, pred, method = "spearman")
  )
}

# write a summary table only if it does not exist yet
write_if_new <- function(x, file) if (!file.exists(file)) write.csv(x, file, row.names = FALSE)

# metrics for each prediction column of a pairwise table
metrics_for <- function(d, methods, obs = "CSE") {
  bind_rows(lapply(methods, function(m) {
    data.frame(method = m, calc_metrics(d[[obs]], d[[m]]))
  }))
}
```

# 1. Response formulations and spatial summaries (Supplementary Table S4)

## Run (not run on knit; several hours per surface, mostly CBER)

``` r
surfaces <- c(rawCSE = "fullRF_CSE.tif", residuals = "fullRF_residuals.tif", rate = "fullRF_rate.tif")
dir.create(file.path(results_dir, "least_cost_paths"), showWarnings = FALSE)

for (stem in names(surfaces)) {
  pred_file <- check_new(file.path(results_dir, paste0("spatial_eval_", stem, "_predictions.rds")))
  path_file <- check_new(file.path(results_dir, "least_cost_paths", paste0("LC_paths_fullRF_", stem, ".shp")))

  ev <- evaluate_surface(raster(file.path(results_dir, surfaces[[stem]])), cber = TRUE, n_cores = n_cores)
  saveRDS(ev$results, pred_file)
  st_write(ev$paths, path_file, quiet = TRUE)
}
```

## Results

``` r
responses <- c(`Raw CSE` = "rawCSE", `IBD residuals` = "residuals", `CSE per km` = "rate")

table_s4 <- bind_rows(lapply(names(responses), function(lbl) {
  d <- readRDS(file.path(results_dir, paste0("spatial_eval_", responses[[lbl]], "_predictions.rds")))
  data.frame(response = lbl, metrics_for(d, c("LCP_mean", "LCP_sum", "CBER")))
}))
table_s4
```

    ##        response   method    n         RSQ         MSE       RMSE        MAE
    ## 1       Raw CSE LCP_mean 1091 0.101254278 0.007288414 0.08537221 0.06685447
    ## 2       Raw CSE  LCP_sum 1091 0.615892809 0.003114933 0.05581158 0.04540066
    ## 3       Raw CSE     CBER 1091 0.567374124 0.003508397 0.05923172 0.04633363
    ## 4 IBD residuals LCP_mean 1091 0.012977113 0.008004301 0.08946676 0.07061746
    ## 5 IBD residuals  LCP_sum 1091 0.002971155 0.008085445 0.08991910 0.07127313
    ## 6 IBD residuals     CBER 1091 0.126298189 0.007085320 0.08417434 0.06665123
    ## 7    CSE per km LCP_mean 1091 0.020119399 0.007946381 0.08914247 0.07077996
    ## 8    CSE per km  LCP_sum 1091 0.412249177 0.004766389 0.06903904 0.05503143
    ## 9    CSE per km     CBER 1091 0.102918244 0.007274920 0.08529314 0.06762456
    ##      Pearson    Spearman
    ## 1  0.3182048  0.30730529
    ## 2  0.7847884  0.80373754
    ## 3  0.7532424  0.75013029
    ## 4  0.1139171  0.12693178
    ## 5 -0.0545083 -0.21941551
    ## 6  0.3553846  0.49013064
    ## 7 -0.1418429  0.05543549
    ## 8  0.6420663  0.66189741
    ## 9  0.3208087  0.36700354

``` r
write_if_new(table_s4, file.path(results_dir, "TableS4_S6_spatial_eval_response_by_method.csv"))

cols <- c("Raw CSE" = "grey15", "IBD residuals" = "grey50", "CSE per km" = "grey80")
for (metric in c("RSQ", "Spearman")) {
  print(
    ggplot(table_s4, aes(x = method, y = .data[[metric]], fill = response)) +
      geom_col(position = "dodge") +
      scale_fill_manual(values = cols) +
      labs(x = "Spatial summary", y = metric, fill = "Response formulation") +
      theme_bw(base_size = 14) +
      theme(panel.grid.minor = element_blank())
  )
}
```

![](../figures/knitted_mds/07-results-response-formulations-1.png)<!-- -->![](../figures/knitted_mds/07-results-response-formulations-2.png)<!-- -->
Raw CSE summarized as the sum along least-cost paths (LCP sum) performs
best and is carried forward to cross-validation (`08`, `09`).

# 2. Projection scale (Supplementary Figure S5a–c)

The final model includes path length (`pix_dist`). To project a local
resistance surface, path length is fixed at a constant value everywhere.
This tests how much that constant matters (1–100 km).

## Run (not run on knit)

``` r
proj_km  <- c(1, 10, 20, 30, 40, 50, 60, 70, 80, 90, 100)
proj_dir <- file.path(results_dir, "projection_screening_LCPsum")
dir.create(proj_dir, showWarnings = FALSE)

rf_final <- readRDS(file.path(results_dir, "rf_mean_full_tuned.rds"))
env <- stack(file.path(data_dir, "processed", "env_stack.grd"))
env$samp_20km <- samp_mean

for (k in proj_km) {
  res_file <- check_new(file.path(proj_dir, paste0("eval_results_LCPsum_", k, "km.csv")))
  env_k <- env
  env_k[["pix_dist"]] <- setValues(env[[1]], k)
  surface_k <- predict(env_k, rf_final, type = "response")
  ev <- evaluate_surface(surface_k, n_cores = n_cores)
  write.csv(ev$results, res_file, row.names = FALSE)
}
```

## Results

``` r
proj_km  <- c(1, 10, 20, 30, 40, 50, 60, 70, 80, 90, 100)
proj_dir <- file.path(results_dir, "projection_screening_LCPsum")

km_summary <- bind_rows(lapply(proj_km, function(k) {
  d <- read.csv(file.path(proj_dir, paste0("eval_results_LCPsum_", k, "km.csv")))
  data.frame(projection_km = k, metrics_for(d, "LCP_sum"))
}))
km_summary
```

    ##    projection_km  method    n       RSQ         MSE       RMSE        MAE
    ## 1              1 LCP_sum 1091 0.6158928 0.003114932 0.05581158 0.04540066
    ## 2             10 LCP_sum 1091 0.6158858 0.003114990 0.05581209 0.04539899
    ## 3             20 LCP_sum 1091 0.6152877 0.003119840 0.05585553 0.04543554
    ## 4             30 LCP_sum 1091 0.6149901 0.003122253 0.05587712 0.04544221
    ## 5             40 LCP_sum 1091 0.6148944 0.003123029 0.05588407 0.04544022
    ## 6             50 LCP_sum 1091 0.6142883 0.003127945 0.05592803 0.04547172
    ## 7             60 LCP_sum 1091 0.6146871 0.003124711 0.05589911 0.04539231
    ## 8             70 LCP_sum 1091 0.6149212 0.003122812 0.05588213 0.04538309
    ## 9             80 LCP_sum 1091 0.6144108 0.003126951 0.05591914 0.04542788
    ## 10            90 LCP_sum 1091 0.6137311 0.003132463 0.05596841 0.04546973
    ## 11           100 LCP_sum 1091 0.6115588 0.003150079 0.05612557 0.04559611
    ##      Pearson  Spearman
    ## 1  0.7847884 0.8037375
    ## 2  0.7847839 0.8037628
    ## 3  0.7844028 0.8033975
    ## 4  0.7842131 0.8032334
    ## 5  0.7841520 0.8032563
    ## 6  0.7837654 0.8028320
    ## 7  0.7840198 0.8032903
    ## 8  0.7841691 0.8034307
    ## 9  0.7838436 0.8029647
    ## 10 0.7834099 0.8025492
    ## 11 0.7820223 0.8016308

Predictions at 1, 2 and 5 km are identical, and change only slightly up
to 20 km; performance declines slightly at larger values. The final
analysis uses 1 km (one pixel).

# 3. Lake resistance (Supplementary Figure S5d–f)

Lake cells are set to 0.5, 1, 1.5 or 2 times the maximum predicted
resistance of the final surface; everything else is held constant. The
final analysis uses 1.

## Run (not run on knit)

``` r
lake_multipliers <- c(0.5, 1, 1.5, 2)
lake_dir <- file.path(results_dir, "lake_resistance_screening_LCPsum")
dir.create(lake_dir, showWarnings = FALSE)

surface <- raster(file.path(results_dir, "fullRF_CSE.tif"))
for (m in lake_multipliers) {
  res_file <- check_new(file.path(lake_dir, paste0("eval_results_lake_", m, "x.csv")))
  ev <- evaluate_surface(surface, lake_mult = m, n_cores = n_cores)
  write.csv(ev$results, res_file, row.names = FALSE)
}
```

## Results

``` r
lake_multipliers <- c(0.5, 1, 1.5, 2)
lake_dir <- file.path(results_dir, "lake_resistance_screening_LCPsum")

lake_summary <- bind_rows(lapply(lake_multipliers, function(m) {
  d <- read.csv(file.path(lake_dir, paste0("eval_results_lake_", m, "x.csv")))
  data.frame(lake_multiplier = m, metrics_for(d, "LCP_sum"))
}))
lake_summary
```

    ##   lake_multiplier  method    n       RSQ         MSE       RMSE        MAE
    ## 1             0.5 LCP_sum 1091 0.4584411 0.004391793 0.06627061 0.05341737
    ## 2             1.0 LCP_sum 1091 0.6158928 0.003114933 0.05581158 0.04540066
    ## 3             1.5 LCP_sum 1091 0.6597989 0.002758874 0.05252498 0.04211561
    ## 4             2.0 LCP_sum 1091 0.6620074 0.002740965 0.05235422 0.04176063
    ##     Pearson  Spearman
    ## 1 0.6770828 0.6910518
    ## 2 0.7847884 0.8037375
    ## 3 0.8122801 0.8260684
    ## 4 0.8136383 0.8272099

Performance is lower when lakes are cheaper than the most resistant land
(0.5), and reaches a plateau at 1.5–2 times the maximum; the value used
(1) is close to that plateau.

# Supplementary Figure S5

``` r
plot_s5 <- function() {
  par(mfrow = c(2, 3), mar = c(4, 4.5, 3, 1))
  panels <- list(
    list(km_summary, "projection_km", "Projection Scale (km)"),
    list(lake_summary, "lake_multiplier", "Lake Resistance Multiplier")
  )
  letters_used <- c("(a)", "(b)", "(c)", "(d)", "(e)", "(f)")
  n <- 0
  for (p in panels) {
    d <- p[[1]]; x <- d[[p[[2]]]]
    for (y in c("RSQ", "MSE", "Spearman")) {
      n <- n + 1
      ylab <- switch(y, RSQ = expression("Spatial " * R^2), MSE = "Spatial MSE",
                     Spearman = "Spearman Correlation")
      plot(x, d[[y]], type = "b", xlab = p[[3]], ylab = ylab)
      mtext(letters_used[n], side = 3, adj = 0, line = 0.5, font = 2)
    }
  }
  par(mfrow = c(1, 1))
}

plot_s5()
```

![](../figures/knitted_mds/07-figure-s5-1.png)<!-- -->

``` r
fig_file <- file.path(results_dir, "figures_pub", "FigS5_spatial_sensitivity.pdf")
if (!file.exists(fig_file)) {
  pdf(fig_file, width = 8, height = 5.5)
  plot_s5()
  dev.off()
}
```

    ## png 
    ##   2

# 4. Surfaces without sampling density, and from linearized FST

Same evaluation (LCP sum, lakes = 1 × maximum) for the two new surfaces
from `05`. The FST surface is compared with observed linearized FST; the
others with observed CSE.

## Run (not run on knit)

``` r
dir.create(file.path(results_dir, "least_cost_paths"), showWarnings = FALSE)
surfaces <- c(nosamp = "fullRF_CSE_nosamp.tif", FSTlin = "fullRF_FSTlin.tif")

for (stem in names(surfaces)) {
  pred_file <- check_new(file.path(results_dir, paste0("spatial_eval_", stem, "_predictions.rds")))
  path_file <- check_new(file.path(results_dir, "least_cost_paths", paste0("LC_paths_fullRF_", stem, ".shp")))

  ev <- evaluate_surface(raster(file.path(results_dir, surfaces[[stem]])), n_cores = n_cores)
  saveRDS(ev$results, pred_file)
  st_write(ev$paths, path_file, quiet = TRUE)
}
```

## Results

``` r
fst <- read.csv(file.path(input_dir, "Gff_FST_linearized.csv"))

d_raw    <- readRDS(file.path(results_dir, "spatial_eval_rawCSE_predictions.rds"))
d_nosamp <- readRDS(file.path(results_dir, "spatial_eval_nosamp_predictions.rds"))
d_fst    <- readRDS(file.path(results_dir, "spatial_eval_FSTlin_predictions.rds"))
d_fst$FST_lin <- fst$FST_lin[match(paste(d_fst$Var1, d_fst$Var2), paste(fst$site1, fst$site2))]

new_surfaces <- bind_rows(
  data.frame(surface = "Final (CSE)",                 observed = "CSE",     metrics_for(d_raw,    "LCP_sum")),
  data.frame(surface = "Without sampling density",    observed = "CSE",     metrics_for(d_nosamp, "LCP_sum")),
  data.frame(surface = "Linearized FST",              observed = "FST_lin", metrics_for(d_fst,    "LCP_sum", obs = "FST_lin"))
)
new_surfaces
```

    ##                    surface observed  method    n       RSQ         MSE
    ## 1              Final (CSE)      CSE LCP_sum 1091 0.6158928 0.003114933
    ## 2 Without sampling density      CSE LCP_sum 1091 0.6273561 0.003021971
    ## 3           Linearized FST  FST_lin LCP_sum 1091 0.6645967 0.004760687
    ##         RMSE        MAE   Pearson  Spearman
    ## 1 0.05581158 0.04540066 0.7847884 0.8037375
    ## 2 0.05497245 0.04491459 0.7920581 0.8067693
    ## 3 0.06899773 0.04794775 0.8152280 0.8580434

``` r
write_if_new(new_surfaces, file.path(results_dir, "spatial_eval_final_nosamp_FSTlin.csv"))
```
