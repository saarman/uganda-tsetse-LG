08 Leave-one-point-out cross-validation (random forest and spatial)
================
Norah Saarman
2026-12-11

- [Overview](#overview)
- [Inputs](#inputs)
- [Outputs (in `results_dir`)](#outputs-in-results_dir)
- [Setup](#setup)
- [Functions](#functions)
- [1. Random forest LOPOCV: fit fold models (not run on
  knit)](#1-random-forest-lopocv-fit-fold-models-not-run-on-knit)
- [2. Random forest LOPOCV: predictions and metrics (not run on
  knit)](#2-random-forest-lopocv-predictions-and-metrics-not-run-on-knit)
- [3. Random forest LOPOCV: results (Supplementary Figure
  S7a)](#3-random-forest-lopocv-results-supplementary-figure-s7a)
- [4. Final model: fitted vs observed, and variable importance across
  folds](#4-final-model-fitted-vs-observed-and-variable-importance-across-folds)
- [5. Spatial LOPOCV: project, rebuild paths, LCP sum (not run on knit;
  many
  hours)](#5-spatial-lopocv-project-rebuild-paths-lcp-sum-not-run-on-knit-many-hours)
- [6. Spatial LOPOCV: metrics (not run on
  knit)](#6-spatial-lopocv-metrics-not-run-on-knit)
- [7. Spatial LOPOCV: results (Supplementary Figure
  S7b)](#7-spatial-lopocv-results-supplementary-figure-s7b)
- [8. North vs South](#8-north-vs-south)
- [9. Sites with a close neighbour](#9-sites-with-a-close-neighbour)

RStudio Configuration: - **R version:** R 4.4.0 (Geospatial packages) -
**Number of cores:** 4 (up to 32 available) - **Account:** saarman-np -
**Partition:** saarman-np (now auto allows multiple simultaneous jobs) -
**Memory per job:** 100G (cluster limit: 1000G total; avoid exceeding
half)

# Overview

Leave-one-point-out cross-validation (LOPOCV): for each of the 67 sites,
a random forest is trained on all pairs not involving that site and
evaluated on the held-out site’s pairs.

1.  **Random forest LOPOCV** (sections 1–3): predictions straight from
    each fold’s model.
2.  **Spatial LOPOCV** (sections 5–7): each fold’s model is projected to
    a surface (path length fixed at 1 km, lakes = maximum predicted
    value), least-cost paths are rebuilt across it, and predicted CSE is
    summed along each path (LCP sum).
3.  **North vs South** summaries (section 8), and a check that sites
    with a close neighbour (2–5 km) do not inflate performance (section
    9).

In both, predictions are calibrated with a linear fit on the training
pairs only, then evaluated on the held-out pairs. Fold-level R² is
unstable when a held-out site’s pairs vary little in CSE, so fold-level
performance is reported as Spearman’s r (rank agreement), alongside RMSE
and MAE; R² is reported pooled across all folds.

**Knitting never refits models or overwrites results.** Model fitting
and evaluation chunks are `eval = FALSE`; they skip folds whose output
already exists. Knitting reads the saved outputs. The variable
importance of the 67 fold models is extracted once (first knit) and
saved, then read.

# Inputs

- `../input/Gff_cse_envCostPaths.csv` - model input from `04`
- `data_dir/processed/env_stack.grd` - environmental stack, from `04`
- `results_dir/rf_mean_full_tuned.rds`, `conditional_importance.csv` -
  final model and its conditional permutation importance, from `05`
- `../input/Gff_11loci_allsites_indinfo.txt` - site clusters

# Outputs (in `results_dir`)

- `lopocv/rf_model_{01-67}.rds` - fold models
- `lopocv_eval_fold_{01-67}_v2.csv`, `metrics_fold_{01-67}_v2.csv` -
  fold predictions and metrics
- `LOPOCV_summary_v2.csv`, `LOPOCV_pooled_summary_v2.csv`,
  `LOPOCV_calibration_summary_v2.csv`
- `lopocv_spatial_LCPsum_k1/spatial_eval_fold_{01-67}.csv`,
  `spatial_metrics_fold_{01-67}.csv`
- `spatial_LOPOCV_LCPsum_k1_summary.csv`,
  `spatial_LOPOCV_LCPsum_k1_pooled_summary.csv`
- `lopocv_fold_importance.csv` - variable importance of each fold model
  (written on the first knit; used for Figure 3 in `10`)
- `LOPOCV_close_neighbour_check.csv` - section 9
- `figures_pub/Fig5a_FigS7a_LOPOCV_RF_Spearman_map.png`,
  `figures_pub/FigS7b_LOPOCV_spatial_Spearman_map.png`,
  `figures_pub/FigSx_variable_importance_LOPOCV.pdf`

# Setup

``` r
library(raster)
library(gdistance)
library(sf)
library(sp)
library(dplyr)
library(tibble)
library(ggplot2)
library(randomForest)
library(foreach)
library(doParallel)
library(rnaturalearth)
```

``` r
# directories
input_dir   <- "../input"
data_dir    <- "/uufs/chpc.utah.edu/common/home/saarman-group1/uganda-tsetse-LG/data"
results_dir <- "/uufs/chpc.utah.edu/common/home/saarman-group1/uganda-tsetse-LG/results"
fold_dir    <- file.path(results_dir, "lopocv")
spatial_dir <- file.path(results_dir, "lopocv_spatial_LCPsum_k1")
fig_dir     <- file.path(results_dir, "figures_pub")

crs_geo <- 4326

# model input; 50-KB excluded as in all analyses
V.table <- read.csv(file.path(input_dir, "Gff_cse_envCostPaths.csv")) %>%
  filter(Var1 != "50-KB", Var2 != "50-KB") %>%
  mutate(id = paste(Var1, Var2, sep = "_"))

# folds: one per site, in alphabetical order (fold i = sites[i])
sites <- sort(unique(c(V.table$Var1, V.table$Var2)))
length(sites)  # 67
```

    ## [1] 67

``` r
predictor_vars <- c(
  paste0("BIO", 1:7, "_mean"), paste0("BIO", 8:11, "S_mean"),
  paste0("BIO", 12:15, "_mean"), paste0("BIO", 16:19, "S_mean"),
  "slope_mean", "alt_mean", "lakes_mean", "riv_3km_mean", "samp_20km_mean",
  "pix_dist"
)
V.model <- V.table[, c("CSEdistance", predictor_vars)]

# site clusters (west merged into south)
site_clusters <- read.delim(file.path(input_dir, "Gff_11loci_allsites_indinfo.txt")) %>%
  dplyr::select(site = SiteCode, Subcluster = SiteMajCluster) %>%
  distinct() %>%
  mutate(Cluster = ifelse(Subcluster == "west", "south", Subcluster))

# site coordinates
site_coords <- bind_rows(
  V.table %>% dplyr::select(site = Var1, lon = long1, lat = lat1),
  V.table %>% dplyr::select(site = Var2, lon = long2, lat = lat2)
) %>% distinct(site, .keep_all = TRUE) %>% arrange(site)
```

# Functions

``` r
# rows of V.table involving / not involving a site
test_rows_for <- function(site) which(V.table$Var1 == site | V.table$Var2 == site)

# linear calibration fitted on training pairs, applied to test predictions
calibrate_pred <- function(obs_train, pred_train, pred_test) {
  keep <- complete.cases(obs_train, pred_train)
  fit <- lm(obs ~ pred, data = data.frame(obs = obs_train[keep], pred = pred_train[keep]))
  out <- rep(NA_real_, length(pred_test))
  keep_test <- complete.cases(pred_test)
  out[keep_test] <- predict(fit, newdata = data.frame(pred = pred_test[keep_test]))
  list(pred_cal = out, intercept = unname(coef(fit)[1]), slope = unname(coef(fit)[2]))
}

calc_metrics <- function(obs, pred) {
  keep <- complete.cases(obs, pred)
  obs <- obs[keep]; pred <- pred[keep]
  data.frame(
    n        = length(obs),
    MSE      = mean((obs - pred)^2),
    RMSE     = sqrt(mean((obs - pred)^2)),
    MAE      = mean(abs(obs - pred)),
    Pearson  = cor(obs, pred),
    Spearman = cor(obs, pred, method = "spearman")
  )
}

pooled_metrics <- function(obs, pred) {
  keep <- complete.cases(obs, pred)
  obs <- obs[keep]; pred <- pred[keep]
  data.frame(
    n               = length(obs),
    pooled_R2       = 1 - sum((obs - pred)^2) / sum((obs - mean(obs))^2),
    pooled_Pearson  = cor(obs, pred),
    pooled_Spearman = cor(obs, pred, method = "spearman"),
    pooled_RMSE     = sqrt(mean((obs - pred)^2)),
    pooled_MAE      = mean(abs(obs - pred))
  )
}

calibration_summary <- function(m) {
  m %>% summarise(
    slope_mean = mean(cal_slope, na.rm = TRUE), slope_sd = sd(cal_slope, na.rm = TRUE),
    slope_min  = min(cal_slope, na.rm = TRUE),  slope_max = max(cal_slope, na.rm = TRUE),
    int_mean   = mean(cal_intercept, na.rm = TRUE), int_sd = sd(cal_intercept, na.rm = TRUE),
    int_min    = min(cal_intercept, na.rm = TRUE),  int_max = max(cal_intercept, na.rm = TRUE)
  )
}

# write a summary file only if it does not exist yet
write_new <- function(x, file) {
  if (file.exists(file)) stop("Exists, not overwritten: ", file, call. = FALSE)
  write.csv(x, file, row.names = FALSE)
}

# cluster colours used in all figures: random forest LOPOCV (as in Fig. 5) and
# darker shades for the spatial (least-cost-path) LOPOCV (as in Fig. S7)
rf_colors  <- c(north = "#1f78b4", south = "#e66101")
lcp_colors <- c(north = "#2A4F6E", south = "#7A4A2A")

# map of fold-level Spearman's r by site (sites with r < 0.3 shown as small points)
lakes_ne  <- st_make_valid(st_read(file.path(data_dir, "raw", "ne_10m_lakes.shp"), quiet = TRUE))
africa_ne <- st_transform(ne_countries(scale = "medium", continent = "Africa", returnclass = "sf"), 4326)
map_extent <- list(x = c(28.6, 35.4), y = c(-1.5, 4.733333))

spearman_map <- function(m, colors, title) {
  d <- site_coords %>%
    left_join(site_clusters, by = "site") %>%
    left_join(m %>% mutate(site = as.character(site)), by = "site") %>%
    mutate(Symbol = ifelse(Spearman < 0.3, "low", "circle")) %>%
    arrange(desc(Spearman))
  ggplot() +
    geom_sf(data = africa_ne, fill = NA, color = "black", linewidth = 0.1) +
    geom_sf(data = lakes_ne, fill = "black", color = NA) +
    geom_point(data = filter(d, Symbol == "circle"),
               aes(x = lon, y = lat, size = Spearman, fill = Cluster),
               shape = 21, color = "black", stroke = 0.3, alpha = 0.4) +
    geom_point(data = filter(d, Symbol == "low"),
               aes(x = lon, y = lat, fill = Cluster),
               shape = 21, color = "black", size = 1, stroke = 0.3, alpha = 0.3) +
    scale_fill_manual(name = "Genetic Cluster", values = colors,
                      labels = c(north = "North", south = "South")) +
    scale_size_continuous(name = "LOPOCV \nSpearman's r", limits = c(0.4, 1.0),
                          breaks = c(0.4, 0.7, 1.0), range = c(2, 7)) +
    guides(fill = guide_legend(override.aes = list(size = 5, alpha = 0.7))) +
    coord_sf(xlim = map_extent$x, ylim = map_extent$y, expand = FALSE) +
    theme_minimal() +
    theme(panel.grid = element_blank(),
          panel.background = element_rect(fill = "white", color = NA),
          plot.background  = element_rect(fill = "white", color = NA)) +
    labs(title = title, x = "Longitude", y = "Latitude")
}

spearman_density <- function(m, colors, title) {
  d <- m %>% mutate(site = as.character(site)) %>% left_join(site_clusters, by = "site")
  ggplot(d, aes(x = Spearman, fill = Cluster)) +
    geom_density(alpha = 0.5, color = NA) +
    scale_fill_manual(values = colors) +
    theme_minimal() +
    labs(title = title, x = "Spearman's r", y = "Density")
}

# NOTE (Dec 11, 2026): the seasonal layers in UgandaBiovarsSeasonalAllYears.tif are named
# BIO8S-11S / BIO16S-19S in the data, but temperature and precipitation are swapped:
# the layers named BIO8S-11S are precipitation and those named BIO16S-19S are temperature
# (checked: BIO16S-19S correlate 0.96-0.99 with BIO1; BIO8S-11S 0.72-0.94 with BIO12).
# Column names are kept (saved models depend on them); only the display labels are corrected.
label_map <- c(
  BIO1 = "Annual Mean Temperature (BIO1)", BIO2 = "Mean Diurnal Temp Range (BIO2)",
  BIO3 = "Isothermality (BIO3)", BIO4 = "Temperature Seasonality (BIO4)",
  BIO5 = "Max Temp of Warmest Month (BIO5)", BIO6 = "Min Temp of Coldest Month (BIO6)",
  BIO7 = "Temperature Annual Range (BIO7)", BIO8S = "Precipitation of Warmest Season (BIO18S)",
  BIO9S = "Precipitation of Coldest Season (BIO19S)", BIO10S = "Precipitation of Wettest Season (BIO16S)",
  BIO11S = "Precipitation of Driest Season (BIO17S)", BIO12 = "Annual Precipitation (BIO12)",
  BIO13 = "Precipitation of Wettest Month (BIO13)", BIO14 = "Precipitation of Driest Month (BIO14)",
  BIO15 = "Precipitation Seasonality (BIO15)", BIO16S = "Mean Temp of Warmest Season (BIO10S)",
  BIO17S = "Mean Temp of Coldest Season (BIO11S)", BIO18S = "Mean Temp of Wettest Season (BIO8S)",
  BIO19S = "Mean Temp of Driest Season (BIO9S)", slope = "Slope", alt = "Altitude",
  lakes = "Lake Presence/Absence", riv_3km = "River Kernel Density (3 km bandwidth)",
  samp_20km = "Sampling Density (20 km bandwidth)", pix_dist = "Geographic Distance"
)
```

# 1. Random forest LOPOCV: fit fold models (not run on knit)

Default `mtry`, 500 trees, seed 42 in every fold. Folds whose model
already exists are skipped.

``` r
cl <- makeCluster(8)
registerDoParallel(cl)
foreach(i = seq_along(sites), .packages = "randomForest") %dopar% {
  model_file <- file.path(fold_dir, sprintf("rf_model_%02d.rds", i))
  if (file.exists(model_file)) return(NULL)
  train_df <- V.model[-test_rows_for(sites[i]), ]
  set.seed(42)
  rf_model <- randomForest(CSEdistance ~ ., data = train_df, ntree = 500, importance = TRUE)
  saveRDS(rf_model, model_file)
  NULL
}
stopCluster(cl)
```

# 2. Random forest LOPOCV: predictions and metrics (not run on knit)

``` r
for (i in seq_along(sites)) {
  eval_file    <- file.path(results_dir, sprintf("lopocv_eval_fold_%02d_v2.csv", i))
  metrics_file <- file.path(results_dir, sprintf("metrics_fold_%02d_v2.csv", i))
  if (file.exists(eval_file) && file.exists(metrics_file)) next

  rf_model <- readRDS(file.path(fold_dir, sprintf("rf_model_%02d.rds", i)))
  test_idx <- test_rows_for(sites[i])
  train_df <- V.model[-test_idx, ]
  test_df  <- V.model[test_idx, ]

  pred_train <- predict(rf_model, newdata = train_df[, -1])
  pred_test  <- predict(rf_model, newdata = test_df[, -1])
  cal <- calibrate_pred(train_df$CSEdistance, pred_train, pred_test)

  eval_df <- data.frame(
    V.table[test_idx, c("Var1", "Var2", "id")],
    CSE = test_df$CSEdistance, pred_raw = pred_test, pred_cal = cal$pred_cal,
    cal_intercept = cal$intercept, cal_slope = cal$slope
  )
  write.csv(eval_df, eval_file, row.names = FALSE)

  imp <- as.data.frame(importance(rf_model))
  metrics_k <- data.frame(
    site = sites[i], cal_intercept = cal$intercept, cal_slope = cal$slope,
    mean_residual = mean(eval_df$CSE - eval_df$pred_cal, na.rm = TRUE),
    calc_metrics(eval_df$CSE, eval_df$pred_cal),
    as.list(setNames(imp[, "%IncMSE"], paste0("IncMSE_", rownames(imp)))),
    as.list(setNames(imp[, "IncNodePurity"], paste0("NodePurity_", rownames(imp))))
  )
  write.csv(metrics_k, metrics_file, row.names = FALSE)
}

# combine
metrics_all <- bind_rows(lapply(sprintf("metrics_fold_%02d_v2.csv", seq_along(sites)),
                                function(f) read.csv(file.path(results_dir, f))))
eval_all <- bind_rows(lapply(sprintf("lopocv_eval_fold_%02d_v2.csv", seq_along(sites)),
                             function(f) read.csv(file.path(results_dir, f))))

write_new(metrics_all, file.path(results_dir, "LOPOCV_summary_v2.csv"))
write_new(pooled_metrics(eval_all$CSE, eval_all$pred_cal), file.path(results_dir, "LOPOCV_pooled_summary_v2.csv"))
write_new(calibration_summary(metrics_all), file.path(results_dir, "LOPOCV_calibration_summary_v2.csv"))
```

# 3. Random forest LOPOCV: results (Supplementary Figure S7a)

``` r
metrics_all    <- read.csv(file.path(results_dir, "LOPOCV_summary_v2.csv"))
pooled_summary <- read.csv(file.path(results_dir, "LOPOCV_pooled_summary_v2.csv"))
pooled_summary
```

    ##      n pooled_R2 pooled_Pearson pooled_Spearman pooled_RMSE pooled_MAE
    ## 1 2182 0.8041449      0.8968776       0.8903838  0.03985341 0.03062131

``` r
read.csv(file.path(results_dir, "LOPOCV_calibration_summary_v2.csv"))
```

    ##   slope_mean    slope_sd slope_min slope_max    int_mean      int_sd
    ## 1   1.060963 0.001597395  1.056195  1.063753 -0.02438989 0.000622406
    ##       int_min     int_max
    ## 1 -0.02534978 -0.02249327

``` r
summary(metrics_all$Spearman)
```

    ##    Min. 1st Qu.  Median    Mean 3rd Qu.    Max. 
    ##  0.4726  0.8368  0.8831  0.8730  0.9214  0.9629

``` r
p_lopocv_map <- spearman_map(metrics_all, rf_colors, "LOPOCV Spearman's r by Site")
p_lopocv_map
```

![](../figures/knitted_mds/08-results-rf-1.png)<!-- -->

``` r
spearman_density(metrics_all, rf_colors, "Distribution of Spearman's r by Cluster (RF LOPOCV)")
```

![](../figures/knitted_mds/08-results-rf-2.png)<!-- -->

``` r
# save the publication figure only if it does not exist yet
map_file <- file.path(fig_dir, "Fig5a_FigS7a_LOPOCV_RF_Spearman_map.png")
if (!file.exists(map_file)) {
  ggsave(map_file, plot = p_lopocv_map, width = 5, height = 6, units = "in", dpi = 600, bg = "white")
}
```

# 4. Final model: fitted vs observed, and variable importance across folds

``` r
rf_final <- readRDS(file.path(results_dir, "rf_mean_full_tuned.rds"))
V.final <- V.model
names(V.final) <- gsub("_mean$", "", names(V.final))

ggplot(data.frame(obs = V.final$CSEdistance, pred = predict(rf_final, newdata = V.final[, -1])),
       aes(x = obs, y = pred)) +
  geom_point(alpha = 0.6) +
  geom_abline(slope = 1, intercept = 0, linetype = "dashed") +
  coord_equal(xlim = c(0, 1), ylim = c(0, 1)) +
  theme_minimal() +
  labs(x = "Observed CSE", y = "(No Model Projection) \n Predicted CSE")
```

![](../figures/knitted_mds/08-full-model-fit-1.png)<!-- -->

Supplementary figure, all predictors, ordered by %IncMSE in the final
model. Left: %IncMSE of the final model (black) and of each of the 67
LOPOCV fold models (grey). Right: conditional permutation importance of
the final model (from `05`). Fold-model importance is extracted once and
saved. (Figure 3, drawn in `10`, shows conditional importance of the
environmental predictors only, with the predictors mapped in Figure 6
highlighted.)

``` r
# importance of the 67 fold models: extracted once, then read
fold_imp_file <- file.path(results_dir, "lopocv_fold_importance.csv")
if (!file.exists(fold_imp_file)) {
  fold_imp <- bind_rows(lapply(seq_along(sites), function(i) {
    imp <- importance(readRDS(file.path(fold_dir, sprintf("rf_model_%02d.rds", i))))
    data.frame(fold = i, site = sites[i], variable = sub("_mean$", "", rownames(imp)),
               IncMSE = imp[, "%IncMSE"], IncNodePurity = imp[, "IncNodePurity"])
  }))
  write.csv(fold_imp, fold_imp_file, row.names = FALSE)
}
fold_imp <- read.csv(fold_imp_file)

imp_final <- importance(rf_final)
final_imp <- data.frame(variable = sub("_mean$", "", rownames(imp_final)),
                        IncMSE = imp_final[, "%IncMSE"], IncNodePurity = imp_final[, "IncNodePurity"])
var_levels <- final_imp$variable[order(final_imp$IncMSE)]

cpi <- read.csv(file.path(results_dir, "conditional_importance.csv"))
panel_levels <- c("%IncMSE", "Conditional permutation importance (increase in OOB MSE)")

imp_all <- bind_rows(
  data.frame(variable = fold_imp$variable, value = fold_imp$IncMSE,
             model = "LOPOCV fold models", panel = panel_levels[1]),
  data.frame(variable = final_imp$variable, value = final_imp$IncMSE,
             model = "Final model", panel = panel_levels[1]),
  data.frame(variable = cpi$variable, value = cpi$conditional,
             model = "Final model", panel = panel_levels[2])
) %>% mutate(variable = factor(variable, levels = var_levels),
             model = factor(model, levels = c("LOPOCV fold models", "Final model")),
             panel = factor(panel, levels = panel_levels))

p_imp_all <- ggplot(imp_all, aes(x = value, y = variable, color = model, size = model, alpha = model)) +
  geom_vline(data = data.frame(panel = factor(panel_levels[2], levels = panel_levels)),
             aes(xintercept = 0), color = "grey60") +
  geom_point() +
  facet_wrap(~ panel, scales = "free_x", strip.position = "bottom") +
  scale_color_manual(values = c("grey70", "black")) +
  scale_size_manual(values = c(2, 3)) +
  scale_alpha_manual(values = c(0.4, 1)) +
  scale_y_discrete(labels = label_map) +
  labs(x = NULL, y = NULL, color = NULL, size = NULL, alpha = NULL) +
  theme_minimal() +
  theme(legend.position = "bottom", strip.placement = "outside",
        strip.text = element_text(size = 11), panel.spacing.x = unit(1.5, "lines"))
p_imp_all
```

![](../figures/knitted_mds/08-variable-importance-1.png)<!-- -->

``` r
imp_all_file <- file.path(fig_dir, "FigSx_variable_importance_LOPOCV.pdf")
if (!file.exists(imp_all_file)) ggsave(imp_all_file, plot = p_imp_all, width = 10, height = 7.5, bg = "white")

# node purity (not in the paper), final and fold models
bind_rows(
  data.frame(variable = fold_imp$variable, value = fold_imp$IncNodePurity, model = "fold"),
  data.frame(variable = final_imp$variable, value = final_imp$IncNodePurity, model = "final")
) %>% mutate(variable = factor(variable, levels = var_levels)) %>%
  ggplot(aes(x = variable, y = value)) +
  geom_point(data = function(d) filter(d, model == "fold"), color = "grey70", alpha = 0.4, size = 2) +
  geom_point(data = function(d) filter(d, model == "final"), color = "black", size = 3) +
  coord_flip() + scale_x_discrete(labels = label_map) +
  labs(x = NULL, y = "Increase in node purity") + theme_minimal()
```

![](../figures/knitted_mds/08-variable-importance-2.png)<!-- -->

# 5. Spatial LOPOCV: project, rebuild paths, LCP sum (not run on knit; many hours)

Each fold’s model is projected with path length fixed at 1 km.
**Sampling density is not held at its mean here** (unlike the published
map from `05` and the full-model evaluation in `07`): each fold’s
surface uses the actual sampling-density layer. Lakes are set to the
maximum predicted value; least-cost paths are rebuilt (16 directions)
and the surface is summed along them. Calibration is fitted on the
training pairs and applied to the held-out pairs. Folds whose output
exists are skipped.

``` r
env <- stack(file.path(data_dir, "processed", "env_stack.grd"))
names(env) <- c(
  "BIO1_mean", "BIO2_mean", "BIO3_mean", "BIO4_mean", "BIO5_mean", "BIO6_mean",
  "BIO7_mean", "BIO8S_mean", "BIO9S_mean", "BIO10S_mean", "BIO11S_mean",
  "BIO12_mean", "BIO13_mean", "BIO14_mean", "BIO15_mean", "BIO16S_mean",
  "BIO17S_mean", "BIO18S_mean", "BIO19S_mean", "alt_mean", "slope_mean",
  "riv_3km_mean", "samp_20km_mean", "lakes_mean", "pix_dist"
)
crs(env) <- crs_geo
env[["pix_dist"]] <- setValues(env[[1]], 1)   # projection at 1 km

lake_mask <- raster(env[["lakes_mean"]])
lake_mask[lake_mask > 0] <- 1

site_pairs <- V.table %>% dplyr::select(id, Var1, Var2, CSE = CSEdistance)

cl <- makeCluster(8)
registerDoParallel(cl)

for (i in seq_along(sites)) {
  site <- sites[i]
  eval_file <- file.path(spatial_dir, sprintf("spatial_eval_fold_%02d.csv", i))
  if (file.exists(eval_file)) next

  rf_model <- readRDS(file.path(fold_dir, sprintf("rf_model_%02d.rds", i)))
  env_i <- env
  names(env_i) <- attr(rf_model$terms, "term.labels")

  # projected surface; lakes = maximum predicted value
  surface <- predict(env_i, rf_model, type = "response")
  surface[lake_mask[] == 1] <- max(values(surface), na.rm = TRUE)

  # resistance -> conductance
  resistance <- surface
  resistance[resistance <= 0] <- min(values(resistance)[values(resistance) > 0], na.rm = TRUE)
  tr_lcp <- geoCorrection(transition(1 / resistance, transitionFunction = mean, directions = 16), type = "c")

  sites_sp <- as(st_transform(st_as_sf(site_coords, coords = c("lon", "lat"), crs = crs_geo),
                              crs(surface)), "Spatial")
  site_index <- setNames(seq_len(nrow(site_coords)), site_coords$site)

  paths_list <- foreach(k = seq_len(nrow(site_pairs)), .packages = c("gdistance", "sp", "sf"),
                        .export = c("site_pairs", "site_index", "sites_sp", "tr_lcp")) %dopar% {
    path <- tryCatch(shortestPath(tr_lcp, sites_sp[site_index[site_pairs$Var1[k]], ],
                                  sites_sp[site_index[site_pairs$Var2[k]], ], output = "SpatialLines"),
                     error = function(e) NULL)
    if (is.null(path)) return(NULL)
    p <- st_as_sf(path)
    p$id <- site_pairs$id[k]
    p
  }
  paths_sf <- do.call(rbind, paths_list[!sapply(paths_list, is.null)])
  st_crs(paths_sf) <- st_crs(surface)

  # LCP sum along each path
  vals <- raster::extract(surface, as(paths_sf, "Spatial"))
  eval_results <- site_pairs %>% left_join(data.frame(
    id = paths_sf$id,
    LCP_sum = sapply(vals, function(x) if (is.null(x) || all(is.na(x))) NA_real_ else sum(x, na.rm = TRUE))
  ), by = "id")

  # calibrate on training pairs, evaluate on held-out pairs
  is_test  <- eval_results$Var1 == site | eval_results$Var2 == site
  train_df <- eval_results[!is_test, ]
  test_df  <- eval_results[is_test, ]
  cal <- calibrate_pred(train_df$CSE, train_df$LCP_sum, test_df$LCP_sum)
  test_df$LCP_sum_cal <- cal$pred_cal

  write.csv(test_df, eval_file, row.names = FALSE)
}

stopCluster(cl)
```

# 6. Spatial LOPOCV: metrics (not run on knit)

``` r
for (i in seq_along(sites)) {
  metrics_file <- file.path(spatial_dir, sprintf("spatial_metrics_fold_%02d.csv", i))
  if (file.exists(metrics_file)) next
  test_df <- read.csv(file.path(spatial_dir, sprintf("spatial_eval_fold_%02d.csv", i)))
  write.csv(data.frame(site = sites[i], projection_km = 1, method = "LCP_sum",
                       calc_metrics(test_df$CSE, test_df$LCP_sum_cal)),
            metrics_file, row.names = FALSE)
}

metrics_spatial <- bind_rows(lapply(sprintf("spatial_metrics_fold_%02d.csv", seq_along(sites)),
                                    function(f) read.csv(file.path(spatial_dir, f))))
eval_spatial <- bind_rows(lapply(sprintf("spatial_eval_fold_%02d.csv", seq_along(sites)),
                                 function(f) read.csv(file.path(spatial_dir, f))))

write_new(metrics_spatial, file.path(results_dir, "spatial_LOPOCV_LCPsum_k1_summary.csv"))
write_new(pooled_metrics(eval_spatial$CSE, eval_spatial$LCP_sum_cal),
          file.path(results_dir, "spatial_LOPOCV_LCPsum_k1_pooled_summary.csv"))
```

# 7. Spatial LOPOCV: results (Supplementary Figure S7b)

``` r
metrics_spatial <- read.csv(file.path(results_dir, "spatial_LOPOCV_LCPsum_k1_summary.csv"))
pooled_spatial  <- read.csv(file.path(results_dir, "spatial_LOPOCV_LCPsum_k1_pooled_summary.csv"))
pooled_spatial
```

    ##      n pooled_R2 pooled_Pearson pooled_Spearman pooled_RMSE pooled_MAE
    ## 1 2182 0.5782235      0.7605472       0.7850421   0.0584843 0.04740392

``` r
summary(metrics_spatial$Spearman)
```

    ##    Min. 1st Qu.  Median    Mean 3rd Qu.    Max. 
    ##  0.5512  0.7636  0.8108  0.7929  0.8617  0.9149

``` r
p_spatial_map <- spearman_map(metrics_spatial, lcp_colors, "Spatial LOPOCV Spearman's r by Site")
p_spatial_map
```

![](../figures/knitted_mds/08-results-spatial-1.png)<!-- -->

``` r
spatial_map_file <- file.path(fig_dir, "FigS7b_LOPOCV_spatial_Spearman_map.png")
if (!file.exists(spatial_map_file)) {
  ggsave(spatial_map_file, plot = p_spatial_map, width = 5, height = 6, units = "in", dpi = 600, bg = "white")
}
spearman_density(metrics_spatial, lcp_colors, "Distribution of Spearman's r by Cluster (spatial LOPOCV)")
```

![](../figures/knitted_mds/08-results-spatial-2.png)<!-- -->

# 8. North vs South

Mean fold-level Spearman’s r and pooled out-of-fold R² by cluster, for
the random forest LOPOCV, and mean fold-level Spearman’s r for the
distance-only model (from `09`).

``` r
by_cluster <- function(m) {
  m %>% mutate(site = as.character(site)) %>%
    left_join(site_clusters, by = "site") %>%
    group_by(Cluster) %>% summarise(mean_Spearman = mean(Spearman, na.rm = TRUE), n_folds = n())
}

# random forest LOPOCV: mean fold-level Spearman
by_cluster(metrics_all)
```

    ## # A tibble: 2 × 3
    ##   Cluster mean_Spearman n_folds
    ##   <chr>           <dbl>   <int>
    ## 1 north           0.869      35
    ## 2 south           0.877      32

``` r
# random forest LOPOCV: pooled out-of-fold R2 by cluster (cluster of the held-out site)
eval_all <- bind_rows(lapply(seq_along(sites), function(i) {
  x <- read.csv(file.path(results_dir, sprintf("lopocv_eval_fold_%02d_v2.csv", i)))
  x$site <- sites[i]
  x
})) %>% left_join(site_clusters, by = "site")

sapply(split(eval_all, eval_all$Cluster), function(x) pooled_metrics(x$CSE, x$pred_cal)$pooled_R2)
```

    ##     north     south 
    ## 0.7700091 0.8028254

``` r
# distance-only model (from 09): mean fold-level Spearman
by_cluster(read.csv(file.path(results_dir, "geodist_LOPOCV_summary.csv")))
```

    ## # A tibble: 2 × 3
    ##   Cluster mean_Spearman n_folds
    ##   <chr>           <dbl>   <int>
    ## 1 north           0.741      35
    ## 2 south           0.645      32

# 9. Sites with a close neighbour

Sites closer than 2 km were merged in `01`; some retained sites still
have a neighbour 2–5 km away. Does a nearby site in the training data
inflate a held-out site’s performance? Fold-level Spearman’s r for these
sites is compared with all other sites (Wilcoxon rank-sum test), for the
random forest and spatial LOPOCV.

``` r
coords_sf <- st_as_sf(site_coords, coords = c("lon", "lat"), crs = crs_geo)
d_km <- units::drop_units(st_distance(coords_sf)) / 1000
diag(d_km) <- NA
close_sites <- site_coords$site[apply(d_km, 1, min, na.rm = TRUE) < 5]
close_sites   # 11 sites
```

    ##  [1] "01-AIN" "02-GAN" "03-DUK" "10-PAG" "12-OLO" "18-BOL" "19-KTC" "28-AKA"
    ##  [9] "30-OLE" "59-EB"  "60-NA"

``` r
close_test <- function(m, label) {
  m <- m %>% mutate(close = as.character(site) %in% close_sites)
  data.frame(
    evaluation = label,
    n_close = sum(m$close), n_other = sum(!m$close),
    mean_Spearman_close = mean(m$Spearman[m$close], na.rm = TRUE),
    mean_Spearman_other = mean(m$Spearman[!m$close], na.rm = TRUE),
    wilcoxon_p = wilcox.test(Spearman ~ close, data = m)$p.value
  )
}
close_table <- bind_rows(close_test(metrics_all, "Random forest LOPOCV"),
                         close_test(metrics_spatial, "Spatial LOPOCV"))
close_table
```

    ##             evaluation n_close n_other mean_Spearman_close mean_Spearman_other
    ## 1 Random forest LOPOCV      11      56           0.8851656           0.8706109
    ## 2       Spatial LOPOCV      11      56           0.8171376           0.7880876
    ##   wilcoxon_p
    ## 1  0.6783740
    ## 2  0.3742051

``` r
write_new_if_missing <- function(x, file) if (!file.exists(file)) write.csv(x, file, row.names = FALSE)
write_new_if_missing(close_table, file.path(results_dir, "LOPOCV_close_neighbour_check.csv"))
```
