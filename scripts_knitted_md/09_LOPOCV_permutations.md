09 LOPOCV permutation null and distance-only baseline
================
Norah Saarman
2026-12-10

- [Overview](#overview)
- [Inputs](#inputs)
- [Outputs (in `results_dir`)](#outputs-in-results_dir)
- [Setup](#setup)
- [Functions](#functions)
- [1. Permutation null: fit models (not run on knit; 100 × 67 random
  forests)](#1-permutation-null-fit-models-not-run-on-knit-100--67-random-forests)
- [2. Permutation null: fold-level Spearman matrix (not run on
  knit)](#2-permutation-null-fold-level-spearman-matrix-not-run-on-knit)
- [3. Observed vs permuted: empirical
  p-values](#3-observed-vs-permuted-empirical-p-values)
- [4. Distance-only baseline (not run on knit;
  fast)](#4-distance-only-baseline-not-run-on-knit-fast)
- [5. Fold-level Spearman’s r by prediction type (Supplementary Figure
  S7c)](#5-fold-level-spearmans-r-by-prediction-type-supplementary-figure-s7c)
- [6. Pooled and fold-level
  summaries](#6-pooled-and-fold-level-summaries)
- [7. Full model vs distance-only: paired sign-permutation
  test](#7-full-model-vs-distance-only-paired-sign-permutation-test)

RStudio Configuration: - **R version:** R 4.4.0 (Geospatial packages) -
**Number of cores:** 4 (up to 32 available) - **Account:** saarman-np -
**Partition:** saarman-np (now auto allows multiple simultaneous jobs) -
**Memory per job:** 100G (cluster limit: 1000G total; avoid exceeding
half)

# Overview

Benchmarks for the LOPOCV results from `08`, using fold-level Spearman’s
r:

1.  **Permutation null:** the full LOPOCV repeated on 100 datasets in
    which CSE is randomly shuffled across pairs (predictors and folds
    fixed). Empirical one-sided p-value for the observed mean fold-level
    Spearman’s r.
2.  **Distance-only baseline:** LOPOCV with a random forest on path
    length and sampling density only (sampling density held at its mean
    for prediction). Paired sign-permutation test (10,000 permutations)
    of full model vs baseline across the 67 held-out sites.
3.  **Comparison figures** (Supplementary Figure S7c) and pooled summary
    tables.

**Knitting never overwrites results.** Model fitting is `eval = FALSE`
(100 × 67 random forests for the null). Knitting reads saved results;
summary tables and figures are written only if they do not exist yet.

# Inputs

- `../input/Gff_cse_envCostPaths.csv` - model input from `04`
- `../input/Gff_11loci_allsites_indinfo.txt` - site clusters
- LOPOCV and spatial LOPOCV summaries from `08`

# Outputs (in `results_dir`)

- `perm_rds_temp/rf_model_perm_{p}_fold_{i}.rds`,
  `spearman_LOPOCV_null_matrix.csv` - permutation null
- `geodist_rds_temp/`, `geodist_LOPOCV_summary.csv`,
  `geodist_LOPOCV_pooled_summary.csv`,
  `geodist_LOPOCV_pooled_predictions.csv` - distance-only baseline
- `LOPOCV_pooled_observed_spatial_geodist_comparison.csv`,
  `LOPOCV_fold_summary_observed_spatial_geodist.csv`,
  `LOPOCV_full_vs_geodist_Spearman_empirical_pvalue.csv`
- `figures_pub/Fig_LOPOCV_*.png`

# Setup

``` r
library(dplyr)
library(ggplot2)
library(randomForest)
library(foreach)
library(doParallel)
```

``` r
input_dir      <- "../input"
results_dir    <- "/uufs/chpc.utah.edu/common/home/saarman-group1/uganda-tsetse-LG/results"
perm_model_dir <- file.path(results_dir, "perm_rds_temp")
geodist_dir    <- file.path(results_dir, "geodist_rds_temp")
fig_dir        <- file.path(results_dir, "figures_pub")

# model input; 50-KB excluded as in all analyses
V.table <- read.csv(file.path(input_dir, "Gff_cse_envCostPaths.csv")) %>%
  filter(Var1 != "50-KB", Var2 != "50-KB") %>%
  mutate(id = paste(Var1, Var2, sep = "_"))

# folds: one per site, alphabetical (same as 08)
sites <- sort(unique(c(V.table$Var1, V.table$Var2)))

predictor_vars <- c(
  paste0("BIO", 1:7, "_mean"), paste0("BIO", 8:11, "S_mean"),
  paste0("BIO", 12:15, "_mean"), paste0("BIO", 16:19, "S_mean"),
  "slope_mean", "alt_mean", "lakes_mean", "riv_3km_mean", "samp_20km_mean",
  "pix_dist"
)
V.model <- V.table[, c("CSEdistance", predictor_vars)]

# cluster of each site (west counted as south)
indinfo <- read.delim(file.path(input_dir, "Gff_11loci_allsites_indinfo.txt"))
north_sites <- unique(indinfo$SiteCode[indinfo$SiteMajCluster == "north"])
cluster_of  <- function(site) ifelse(site %in% north_sites, "north", "south")
```

# Functions

``` r
test_rows_for <- function(site) which(V.table$Var1 == site | V.table$Var2 == site)

# linear calibration fitted on training pairs, applied to test predictions
calibrate_pred <- function(obs_train, pred_train, pred_test) {
  keep <- complete.cases(obs_train, pred_train)
  fit <- lm(obs ~ pred, data = data.frame(obs = obs_train[keep], pred = pred_train[keep]))
  out <- rep(NA_real_, length(pred_test))
  keep_test <- complete.cases(pred_test)
  out[keep_test] <- predict(fit, newdata = data.frame(pred = pred_test[keep_test]))
  list(pred_cal = out, fit = fit)
}

calc_metrics <- function(obs, pred) {
  keep <- complete.cases(obs, pred)
  obs <- obs[keep]; pred <- pred[keep]
  data.frame(n = length(obs), MSE = mean((obs - pred)^2), RMSE = sqrt(mean((obs - pred)^2)),
             MAE = mean(abs(obs - pred)), Pearson = cor(obs, pred),
             Spearman = cor(obs, pred, method = "spearman"))
}

calc_pooled_metrics <- function(obs, pred) {
  keep <- complete.cases(obs, pred)
  obs <- obs[keep]; pred <- pred[keep]
  data.frame(n = length(obs), pooled_MSE = mean((obs - pred)^2),
             pooled_RMSE = sqrt(mean((obs - pred)^2)), pooled_MAE = mean(abs(obs - pred)),
             pooled_Pearson = cor(obs, pred), pooled_Spearman = cor(obs, pred, method = "spearman"),
             pooled_R2 = 1 - sum((obs - pred)^2) / sum((obs - mean(obs))^2))
}

# one-sided empirical p-value: share of null values >= observed (with +1 correction)
empirical_p <- function(null, observed) {
  (sum(null >= observed, na.rm = TRUE) + 1) / (sum(!is.na(null)) + 1)
}

# write derived tables and figures only if they do not exist yet
write_if_new <- function(x, file) if (!file.exists(file)) write.csv(x, file, row.names = FALSE)
ggsave_if_new <- function(file, plot, ...) if (!file.exists(file)) ggsave(file, plot = plot, ...)
```

# 1. Permutation null: fit models (not run on knit; 100 × 67 random forests)

For each permutation `p`, CSE is shuffled across pairs with
`set.seed(500 + p)`, then the full LOPOCV is repeated. Existing model
files are skipped.

``` r
n_perm <- 100
dir.create(perm_model_dir, showWarnings = FALSE)

cl <- makeCluster(8)
registerDoParallel(cl)
foreach(p = 1:n_perm, .packages = "randomForest") %dopar% {
  set.seed(500 + p)
  V.model_perm <- V.model
  V.model_perm$CSEdistance <- sample(V.model_perm$CSEdistance)

  for (i in seq_along(sites)) {
    model_file <- file.path(perm_model_dir, sprintf("rf_model_perm_%02d_fold_%02d.rds", p, i))
    if (file.exists(model_file)) next
    train_df <- V.model_perm[-test_rows_for(sites[i]), ]
    saveRDS(randomForest(CSEdistance ~ ., data = train_df, ntree = 500), model_file)
  }
  NULL
}
stopCluster(cl)
```

# 2. Permutation null: fold-level Spearman matrix (not run on knit)

``` r
n_perm <- 100
spearman_null <- matrix(NA_real_, nrow = length(sites), ncol = n_perm,
                        dimnames = list(sites, paste0("perm_", seq_len(n_perm))))

for (p in seq_len(n_perm)) {
  # same shuffle as in section 1
  set.seed(500 + p)
  V.model_perm <- V.model
  V.model_perm$CSEdistance <- sample(V.model_perm$CSEdistance)

  for (i in seq_along(sites)) {
    rf_model <- readRDS(file.path(perm_model_dir, sprintf("rf_model_perm_%02d_fold_%02d.rds", p, i)))
    test_idx <- test_rows_for(sites[i])
    train_df <- V.model_perm[-test_idx, ]
    test_df  <- V.model_perm[test_idx, ]
    cal <- calibrate_pred(train_df$CSEdistance,
                          predict(rf_model, newdata = train_df[, predictor_vars]),
                          predict(rf_model, newdata = test_df[, predictor_vars]))
    keep <- complete.cases(test_df$CSEdistance, cal$pred_cal)
    spearman_null[i, p] <- cor(test_df$CSEdistance[keep], cal$pred_cal[keep], method = "spearman")
  }
}

null_file <- file.path(results_dir, "spearman_LOPOCV_null_matrix.csv")
if (file.exists(null_file)) stop("Exists, not overwritten: ", null_file)
write.csv(spearman_null, null_file, row.names = TRUE)
```

# 3. Observed vs permuted: empirical p-values

``` r
metrics_obs <- read.csv(file.path(results_dir, "LOPOCV_summary_v2.csv"))
spearman_null <- as.matrix(read.csv(file.path(results_dir, "spearman_LOPOCV_null_matrix.csv"),
                                    row.names = 1, check.names = FALSE))
spearman_null <- spearman_null[match(metrics_obs$site, rownames(spearman_null)), ]

obs_cluster <- cluster_of(metrics_obs$site)

bind_rows(lapply(c("all", "north", "south"), function(cl) {
  rows <- if (cl == "all") rep(TRUE, nrow(metrics_obs)) else obs_cluster == cl
  obs_mean  <- mean(metrics_obs$Spearman[rows], na.rm = TRUE)
  null_mean <- apply(spearman_null[rows, , drop = FALSE], 2, mean, na.rm = TRUE)
  data.frame(cluster = cl, observed_mean_Spearman = obs_mean,
             null_min = min(null_mean), null_max = max(null_mean),
             empirical_p_one_sided = empirical_p(null_mean, obs_mean))
}))
```

    ##   cluster observed_mean_Spearman    null_min   null_max empirical_p_one_sided
    ## 1     all              0.8730005 -0.08170052 0.06704396            0.00990099
    ## 2   north              0.8689949 -0.09280367 0.11854196            0.00990099
    ## 3   south              0.8773816 -0.11799395 0.09944556            0.00990099

# 4. Distance-only baseline (not run on knit; fast)

Random forest on path length and sampling density only. Sampling density
is used in training and held at its mean for prediction. Existing fold
files are skipped.

``` r
dir.create(geodist_dir, showWarnings = FALSE)
samp_mean_geodist <- mean(V.table$samp_20km_mean, na.rm = TRUE)
V.model_geodist <- V.table[, c("CSEdistance", "pix_dist", "samp_20km_mean")]

cl <- makeCluster(8)
registerDoParallel(cl)
foreach(i = seq_along(sites), .packages = c("dplyr", "randomForest")) %dopar% {
  metrics_file <- file.path(geodist_dir, sprintf("geodist_metrics_fold_%02d.csv", i))
  if (file.exists(metrics_file)) return(NULL)

  test_idx <- test_rows_for(sites[i])
  train_df <- V.model_geodist[-test_idx, ]
  test_df  <- V.model_geodist[test_idx, ]

  set.seed(7000 + i)
  rf_model <- randomForest(CSEdistance ~ ., data = train_df, ntree = 500)
  saveRDS(rf_model, file.path(geodist_dir, sprintf("rf_model_geodist_fold_%02d.rds", i)))

  # sampling density held at its mean for prediction
  train_x <- train_df[, -1]; train_x$samp_20km_mean <- samp_mean_geodist
  test_x  <- test_df[, -1];  test_x$samp_20km_mean  <- samp_mean_geodist

  cal <- calibrate_pred(train_df$CSEdistance, predict(rf_model, train_x), predict(rf_model, test_x))
  saveRDS(cal$fit, file.path(geodist_dir, sprintf("geodist_calibration_fit_fold_%02d.rds", i)))

  write.csv(data.frame(fold = i, site = sites[i], calc_metrics(test_df$CSEdistance, cal$pred_cal)),
            metrics_file, row.names = FALSE)
  write.csv(data.frame(fold = i, site = sites[i], id = V.table$id[test_idx],
                       obs = test_df$CSEdistance, pred = cal$pred_cal),
            file.path(geodist_dir, sprintf("geodist_predictions_fold_%02d.csv", i)), row.names = FALSE)
  NULL
}
stopCluster(cl)

geodist_fold_metrics <- bind_rows(lapply(sprintf("geodist_metrics_fold_%02d.csv", seq_along(sites)),
                                         function(f) read.csv(file.path(geodist_dir, f))))
geodist_predictions  <- bind_rows(lapply(sprintf("geodist_predictions_fold_%02d.csv", seq_along(sites)),
                                         function(f) read.csv(file.path(geodist_dir, f))))

for (f in c("geodist_LOPOCV_summary.csv", "geodist_LOPOCV_pooled_predictions.csv", "geodist_LOPOCV_pooled_summary.csv")) {
  if (file.exists(file.path(results_dir, f))) stop("Exists, not overwritten: ", f)
}
write.csv(geodist_fold_metrics, file.path(results_dir, "geodist_LOPOCV_summary.csv"), row.names = FALSE)
write.csv(geodist_predictions,  file.path(results_dir, "geodist_LOPOCV_pooled_predictions.csv"), row.names = FALSE)
write.csv(calc_pooled_metrics(geodist_predictions$obs, geodist_predictions$pred),
          file.path(results_dir, "geodist_LOPOCV_pooled_summary.csv"), row.names = FALSE)
```

# 5. Fold-level Spearman’s r by prediction type (Supplementary Figure S7c)

``` r
metrics_spatial <- read.csv(file.path(results_dir, "spatial_LOPOCV_LCPsum_k1_summary.csv"))
metrics_geodist <- read.csv(file.path(results_dir, "geodist_LOPOCV_summary.csv"))

fold_df <- function(m, method) data.frame(site = m$site, cluster = cluster_of(m$site),
                                          spearman = m$Spearman, method = method)
perm_df <- data.frame(
  site     = rep(rownames(spearman_null), ncol(spearman_null)),
  cluster  = cluster_of(rep(rownames(spearman_null), ncol(spearman_null))),
  spearman = as.vector(spearman_null),
  method   = "Permuted"
)

plot_df <- bind_rows(fold_df(metrics_obs, "Observed"), fold_df(metrics_spatial, "Spatial"),
                     fold_df(metrics_geodist, "Geodist"), perm_df)
plot_df$method  <- factor(plot_df$method, levels = c("Observed", "Spatial", "Geodist", "Permuted"))
plot_df$cluster <- factor(plot_df$cluster, levels = c("north", "south"))

fills <- c(Observed.north = "#1f78b4", Observed.south = "#e66101",
           Spatial.north  = "#2A4F6E", Spatial.south  = "#7A4A2A",
           Geodist.north  = "#7BA7C7", Geodist.south  = "#C79A72",
           Permuted.north = "#4A545E", Permuted.south = "#5A4F49")
labels <- c(Observed.north = "RF-predicted North",      Observed.south = "RF-predicted South",
            Spatial.north  = "LCP-predicted North",     Spatial.south  = "LCP-predicted South",
            Geodist.north  = "Geodist-predicted North", Geodist.south  = "Geodist-predicted South",
            Permuted.north = "Null-predicted North",    Permuted.south = "Null-predicted South")
alphas <- c(Observed = 0.6, Spatial = 0.5, Geodist = 0.45, Permuted = 0.3)

# overlapping count densities; permuted counts are divided by the 100 permutations
spearman_density_plot <- function(methods, title, fill_values = fills, label_values = labels,
                                  xlim = c(-1, 1)) {
  d <- droplevels(filter(plot_df, method %in% methods))
  p <- ggplot(d, aes(x = spearman, fill = interaction(method, cluster, sep = ".")))
  for (m in methods) {
    scale_by <- if (m == "Permuted") 100 else 1
    p <- p + geom_density(data = filter(d, method == m), aes(y = after_stat(count / scale_by)),
                          alpha = alphas[[m]], color = NA, position = "identity")
  }
  keys <- as.vector(outer(methods, c("north", "south"), paste, sep = "."))
  keys <- keys[order(match(sub("\\..*", "", keys), methods))]
  p +
    scale_fill_manual(name = "Prediction type", breaks = keys,
                      values = fill_values[keys], labels = label_values[keys]) +
    coord_cartesian(xlim = xlim) +
    theme_minimal() +
    theme(panel.background = element_rect(fill = "white", color = NA),
          plot.background  = element_rect(fill = "white", color = NA),
          legend.background = element_rect(fill = "white", color = NA),
          legend.key = element_rect(fill = "white", color = NA)) +
    labs(title = title, x = "Spearman's r", y = "Count")
}

# all four prediction types (Supplementary Figure S7c)
p_all4 <- spearman_density_plot(c("Observed", "Spatial", "Geodist", "Permuted"),
                                "Fold-level LOPOCV Spearman by prediction type and cluster")
p_all4
```

![](../figures/knitted_mds/09-comparison-figures-1.png)<!-- -->

``` r
ggsave_if_new(file.path(fig_dir, "Fig_LOPOCV_obs_spatial_geodist_permuted.png"), p_all4,
              width = 7, height = 2.8, units = "in", dpi = 600, bg = "white")

# observed, spatial and permuted
p_obs_perm <- spearman_density_plot(c("Observed", "Spatial", "Permuted"),
                                    "Fold-level LOPOCV Spearman by prediction type and cluster")
p_obs_perm
```

![](../figures/knitted_mds/09-comparison-figures-2.png)<!-- -->

``` r
ggsave_if_new(file.path(fig_dir, "Fig_LOPOCV_obs_vs_permuted.png"), p_obs_perm,
              width = 7, height = 2.8, units = "in", dpi = 600, bg = "white")

# observed, spatial and distance-only
p_geodist <- spearman_density_plot(c("Observed", "Spatial", "Geodist"),
                                   "Fold-level LOPOCV Spearman with geodist-only baseline")
p_geodist
```

![](../figures/knitted_mds/09-comparison-figures-3.png)<!-- -->

``` r
ggsave_if_new(file.path(fig_dir, "Fig_LOPOCV_obs_spatial_geodist_only.png"), p_geodist,
              width = 7, height = 2.8, units = "in", dpi = 600)

# full model vs distance-only
rng <- range(filter(plot_df, method %in% c("Observed", "Geodist"))$spearman, na.rm = TRUE)
pad <- max(diff(rng) * 0.05, 0.05)
fills_fg  <- replace(fills, c("Geodist.north", "Geodist.south"), c("#4A545E", "#5A4F49"))
labels_fg <- replace(labels, c("Observed.north", "Observed.south", "Geodist.north", "Geodist.south"),
                     c("Full model North", "Full model South", "Distance-only North", "Distance-only South"))
p_full_vs_geodist <- spearman_density_plot(
  c("Observed", "Geodist"),
  "Fold-level LOPOCV Spearman: full RF vs geodist-only baseline",
  fill_values = fills_fg, label_values = labels_fg,
  xlim = rng + c(-pad, pad)
)
p_full_vs_geodist
```

![](../figures/knitted_mds/09-comparison-figures-4.png)<!-- -->

``` r
ggsave_if_new(file.path(fig_dir, "Fig_LOPOCV_fullRF_vs_geodist_Spearman.png"), p_full_vs_geodist,
              width = 6, height = 5, units = "in", dpi = 600, bg = "white")
```

# 6. Pooled and fold-level summaries

``` r
pooled_compare <- bind_rows(
  data.frame(method = "Observed", read.csv(file.path(results_dir, "LOPOCV_pooled_summary_v2.csv"))),
  data.frame(method = "Spatial",  read.csv(file.path(results_dir, "spatial_LOPOCV_LCPsum_k1_pooled_summary.csv"))),
  data.frame(method = "Geodist",  read.csv(file.path(results_dir, "geodist_LOPOCV_pooled_summary.csv")))
) %>% dplyr::select(method, pooled_R2, pooled_RMSE, pooled_MAE, pooled_Pearson, pooled_Spearman)
pooled_compare
```

    ##     method pooled_R2 pooled_RMSE pooled_MAE pooled_Pearson pooled_Spearman
    ## 1 Observed 0.8041449  0.03985341 0.03062131      0.8968776       0.8903838
    ## 2  Spatial 0.5782235  0.05848430 0.04740392      0.7605472       0.7850421
    ## 3  Geodist 0.5051725  0.06334685 0.05018125      0.7126573       0.7277357

``` r
write_if_new(pooled_compare, file.path(results_dir, "LOPOCV_pooled_observed_spatial_geodist_comparison.csv"))

fold_summary <- plot_df %>%
  filter(method != "Permuted") %>%
  group_by(method, cluster) %>%
  summarise(n_sites = n(), mean_Spearman = mean(spearman, na.rm = TRUE),
            median_Spearman = median(spearman, na.rm = TRUE), sd_Spearman = sd(spearman, na.rm = TRUE),
            .groups = "drop")
fold_summary
```

    ## # A tibble: 6 × 6
    ##   method   cluster n_sites mean_Spearman median_Spearman sd_Spearman
    ##   <fct>    <fct>     <int>         <dbl>           <dbl>       <dbl>
    ## 1 Observed north        35         0.869           0.878      0.0605
    ## 2 Observed south        32         0.877           0.893      0.0915
    ## 3 Spatial  north        35         0.813           0.818      0.0531
    ## 4 Spatial  south        32         0.771           0.803      0.117 
    ## 5 Geodist  north        35         0.741           0.759      0.0780
    ## 6 Geodist  south        32         0.645           0.700      0.159

``` r
write_if_new(fold_summary, file.path(results_dir, "LOPOCV_fold_summary_observed_spatial_geodist.csv"))
```

# 7. Full model vs distance-only: paired sign-permutation test

Is fold-level Spearman’s r higher for the full model than for the
distance-only baseline, paired by held-out site? The sign of each site’s
difference is flipped at random 10,000 times.

``` r
paired <- metrics_obs %>%
  dplyr::select(site, Spearman_obs = Spearman) %>%
  inner_join(metrics_geodist %>% dplyr::select(site, Spearman_geodist = Spearman), by = "site") %>%
  mutate(diff = Spearman_obs - Spearman_geodist)

obs_mean_diff <- mean(paired$diff, na.rm = TRUE)

set.seed(12345)
n_perm_geodist <- 10000
perm_mean_diff <- replicate(n_perm_geodist, {
  signs <- sample(c(-1, 1), size = nrow(paired), replace = TRUE)
  mean(paired$diff * signs, na.rm = TRUE)
})

paired_test <- data.frame(
  metric = "Spearman",
  comparison = "Full RF LOPOCV vs geodist-only LOPOCV",
  n_sites = nrow(paired),
  mean_full_RF = mean(paired$Spearman_obs, na.rm = TRUE),
  mean_geodist = mean(paired$Spearman_geodist, na.rm = TRUE),
  mean_difference = obs_mean_diff,
  empirical_p_one_sided = (sum(perm_mean_diff >= obs_mean_diff, na.rm = TRUE) + 1) / (n_perm_geodist + 1),
  n_permutations = n_perm_geodist
)
paired_test
```

    ##     metric                            comparison n_sites mean_full_RF
    ## 1 Spearman Full RF LOPOCV vs geodist-only LOPOCV      67    0.8730005
    ##   mean_geodist mean_difference empirical_p_one_sided n_permutations
    ## 1    0.6954173       0.1775832             9.999e-05          10000

``` r
write_if_new(paired_test, file.path(results_dir, "LOPOCV_full_vs_geodist_Spearman_empirical_pvalue.csv"))
```
