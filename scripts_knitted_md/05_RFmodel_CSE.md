05 Random forest models of genetic distance (CSE)
================
Norah Saarman
2026-12-10

- [Overview](#overview)
- [Inputs](#inputs)
- [Outputs (in `results_dir` unless
  noted)](#outputs-in-results_dir-unless-noted)
- [Setup](#setup)
- [1. Choose the predictor summary: mean, median or
  mode](#1-choose-the-predictor-summary-mean-median-or-mode)
- [2. Correlation structure of the mean environmental predictors
  (PCA)](#2-correlation-structure-of-the-mean-environmental-predictors-pca)
- [3. Final model](#3-final-model)
  - [Tune and fit (not run on knit)](#tune-and-fit-not-run-on-knit)
  - [Load the final model](#load-the-final-model)
  - [Convergence: OOB error across trees (Supplementary Figure
    S4)](#convergence-oob-error-across-trees-supplementary-figure-s4)
- [4. Projected CSE surface](#4-projected-cse-surface)
  - [Project (not run on knit)](#project-not-run-on-knit)
  - [Plot predicted CSE](#plot-predicted-cse)
- [5. Predicted connectivity and habitat
  suitability](#5-predicted-connectivity-and-habitat-suitability)
- [6. Variable importance of the final
  model](#6-variable-importance-of-the-final-model)
- [7. Conditional permutation
  importance](#7-conditional-permutation-importance)
  - [Compute (not run on knit; install with
    `install.packages("permimp")`; may take an hour or
    more)](#compute-not-run-on-knit-install-with-installpackagespermimp-may-take-an-hour-or-more)
  - [Results](#results)
- [8. Comparison model with PCA-pruned
  predictors](#8-comparison-model-with-pca-pruned-predictors)
- [9. Model without the sampling-density
  predictor](#9-model-without-the-sampling-density-predictor)
  - [Fit and project (not run on
    knit)](#fit-and-project-not-run-on-knit)
  - [Compare with the final model](#compare-with-the-final-model)
- [10. Alternative genetic distance: linearized
  FST](#10-alternative-genetic-distance-linearized-fst)
  - [Fit and project (not run on
    knit)](#fit-and-project-not-run-on-knit-1)
  - [Compare with the CSE model](#compare-with-the-cse-model)
- [11. Alternative response
  formulations](#11-alternative-response-formulations)
  - [Fit and project (not run on
    knit)](#fit-and-project-not-run-on-knit-2)
  - [Load and map](#load-and-map)
- [12. River kernel bandwidth sensitivity (Supplementary Table
  S5)](#12-river-kernel-bandwidth-sensitivity-supplementary-table-s5)
- [13. Sampling layout: nearest-neighbour
  distances](#13-sampling-layout-nearest-neighbour-distances)

RStudio Configuration: - **R version:** R 4.4.0 (Geospatial packages) -
**Number of cores:** 4 (up to 32 available) - **Account:** saarman-np -
**Partition:** saarman-np (now auto allows multiple simultaneous jobs) -
**Memory per job:** 100G (cluster limit: 1000G total; avoid exceeding
half)

# Overview

All random forest models of pairwise genetic distance (CSE):

1.  Choose the predictor summary (mean, median or mode along least-cost
    paths)
2.  Correlation structure of the environmental predictors (PCA)
3.  Final tuned model, and convergence check
4.  Projection of predicted CSE across the study area
5.  Predicted connectivity and habitat suitability maps
6.  Variable importance
7.  Conditional permutation importance, accounting for correlated
    predictors
8.  Comparison model with PCA-pruned predictors
9.  Model without the sampling-density predictor
10. Alternative genetic distance: linearized FST
11. Alternative response formulations (IBD residuals, CSE per km);
    spatially evaluated in `07`
12. River kernel bandwidth sensitivity (Supplementary Table S5)
13. Sampling layout: nearest-neighbour distances

**Knitting never overwrites results.** Chunks that fit models or write
files are `eval = FALSE`; the saved results are loaded instead. To
reproduce a step, run that chunk by hand.

# Inputs

- `../input/Gff_cse_envCostPaths.csv` - model input from `04`: CSE, path
  length (`pix_dist`) and environmental summaries along each least-cost
  path
- `data_dir/processed/env_stack.grd` - environmental stack for
  projection, from `04`
- `data_dir/processed/LC_paths.shp` - least-cost paths, from `03` (river
  sensitivity only)
- `data_dir/processed/river_kernel_density_{1,2,3,5,10}km.tif` - from
  `02` (river sensitivity only)
- `data_dir/FAO_fuscipes_2001.tif`, `data_dir/SDM_2018update.tif` -
  habitat suitability
- `data_dir/raw/ne_10m_lakes.shp` - lakes, for maps
- `../input/Gff_FST_linearized.csv` - linearized FST for the modelled
  pairs, from `01` (section 10 only)

# Outputs (in `results_dir` unless noted)

- `rf_mean_full_tuned.rds` - **final model**
- `fullRF_CSE.tif` - **projected CSE surface** (sampling density held at
  its mean)
- `conditional_importance.csv` - conditional and unconditional
  permutation importance of the final model
- `rf_mean_pcapruned_tuned.rds` - PCA-pruned comparison model
- `rf_nosamp_tuned.rds`, `fullRF_CSE_nosamp.tif` - model and surface
  without sampling density
- `rf_fstlin_tuned.rds`, `fullRF_FSTlin.tif` - model and surface with
  linearized FST as the response
- `rf_residuals.rds`, `fullRF_residuals.tif` - IBD-residual model and
  surface
- `rf_rate.rds`, `fullRF_rate.tif` - CSE-per-km model and surface
- `river_kernel_sensitivity.csv` - Table S5
- `../data/final_CSE_table.csv` - the 1,091 CSE values used in all
  models

# Setup

``` r
library(randomForest)
library(raster)
library(terra)
library(sf)
library(dplyr)
library(tibble)
library(readr)
library(ggplot2)
library(viridis)
```

``` r
# directories
data_dir    <- "/uufs/chpc.utah.edu/common/home/saarman-group1/uganda-tsetse-LG/data"
input_dir   <- "../input"
results_dir <- "/uufs/chpc.utah.edu/common/home/saarman-group1/uganda-tsetse-LG/results"

# model input; 50-KB is excluded from all analyses (see input/README.md)
V.table_full <- read.csv(file.path(input_dir, "Gff_cse_envCostPaths.csv"))
V.table <- V.table_full %>%
  filter(Var1 != "50-KB", Var2 != "50-KB") %>%
  mutate(id = paste(Var1, Var2, sep = "_"))

table(V.table$Pop1_cluster)                    # 595 north, 496 south
```

    ## 
    ## north south 
    ##   595   496

``` r
length(unique(c(V.table$Var1, V.table$Var2)))  # 67 sites
```

    ## [1] 67

``` r
# Sampling density is held at this value when projecting, so it does not
# shape the maps directly. It is the mean of samp_20km_mean over all 1,123
# pairs in the input table (including 50-KB); fixed here so that projections
# match the published surfaces.
samp_mean <- 1.027064e-11

# save an R object only if the file does not exist yet (never overwrite results)
save_new <- function(object, file) {
  if (file.exists(file)) stop("Exists, not overwritten: ", file, call. = FALSE)
  saveRDS(object, file)
}

# final predictors: mean of each layer along the path, plus path length
final_vars <- c(
  paste0("BIO", 1:7, "_mean"), paste0("BIO", 8:11, "S_mean"),
  paste0("BIO", 12:15, "_mean"), paste0("BIO", 16:19, "S_mean"),
  "slope_mean", "alt_mean", "lakes_mean", "riv_3km_mean", "samp_20km_mean",
  "pix_dist"
)

# model table with "_mean" dropped from names, to match raster layer names
make_model_data <- function(response, vars = final_vars) {
  d <- data.frame(y = response, V.table[, vars])
  names(d) <- gsub("_mean$", "", names(d))
  d
}

# plot labels for predictors
label_map <- c(
  BIO1   = "Annual Mean Temperature (BIO1)",
  BIO2   = "Mean Diurnal Temp Range (BIO2)",
  BIO3   = "Isothermality (BIO3)",
  BIO4   = "Temperature Seasonality (BIO4)",
  BIO5   = "Max Temp of Warmest Month (BIO5)",
  BIO6   = "Min Temp of Coldest Month (BIO6)",
  BIO7   = "Temperature Annual Range (BIO7)",
  BIO8S  = "Mean Temp of Wettest Season (BIO8S)",
  BIO9S  = "Mean Temp of Driest Season (BIO9S)",
  BIO10S = "Mean Temp of Warmest Season (BIO10S)",
  BIO11S = "Mean Temp of Coldest Season (BIO11S)",
  BIO12  = "Annual Precipitation (BIO12)",
  BIO13  = "Precipitation of Wettest Month (BIO13)",
  BIO14  = "Precipitation of Driest Month (BIO14)",
  BIO15  = "Precipitation Seasonality (BIO15)",
  BIO16S = "Precipitation of Wettest Season (BIO16S)",
  BIO17S = "Precipitation of Driest Season (BIO17S)",
  BIO18S = "Precipitation of Warmest Season (BIO18S)",
  BIO19S = "Precipitation of Coldest Season (BIO19S)",
  slope  = "Slope",
  alt    = "Altitude",
  lakes  = "Lake Presence/Absence",
  riv_3km = "River Kernel Density (3 km bandwidth)",
  samp_20km = "Sampling Density (20 km bandwidth)",
  pix_dist = "Geographic Distance (km)"
)

# dot plot of importance (type 1 = %IncMSE, type 2 = node purity)
plot_importance <- function(model, type = 1, title = "Variable importance") {
  imp <- importance(model, type = type) %>%
    as.data.frame() %>%
    rownames_to_column("variable")
  names(imp)[2] <- "value"
  imp$variable <- factor(imp$variable, levels = imp$variable[order(imp$value)])
  ggplot(imp, aes(x = variable, y = value)) +
    geom_point(size = 3) +
    coord_flip() +
    scale_x_discrete(labels = label_map) +
    labs(x = NULL, y = ifelse(type == 1, "%IncMSE", "Increase in Node Purity"),
         title = title) +
    theme_minimal()
}

# lakes and country outlines for maps
lakes_sf <- st_make_valid(st_read(file.path(data_dir, "raw/ne_10m_lakes.shp"), quiet = TRUE))
africa   <- rnaturalearth::ne_countries(continent = "Africa", scale = "medium", returnclass = "sf")
add_outlines <- function(r, lake_col = "black", lwd = 0.25) {
  ext <- st_as_sfc(st_bbox(r))
  st_crs(ext) <- st_crs(r)
  plot(st_geometry(st_intersection(st_transform(lakes_sf, st_crs(r)), ext)),
       col = lake_col, border = NA, add = TRUE)
  plot(st_geometry(st_intersection(africa, ext)), border = "black", lwd = lwd, add = TRUE)
}
```

Save the 1,091 CSE values used in all models (written only if the file
does not exist yet).

``` r
final_cse_file <- "../data/final_CSE_table.csv"
if (!file.exists(final_cse_file)) {
  V.table %>%
    filter(Pop1_cluster == Pop2_cluster) %>%
    transmute(site1 = Var1, site2 = Var2, CSE = CSEdistance,
              lat1, long1, lat2, long2,
              cluster1 = Pop1_cluster, cluster2 = Pop2_cluster) %>%
    arrange(cluster1, site1, site2) %>%
    write_csv(final_cse_file)
}
```

# 1. Choose the predictor summary: mean, median or mode

Fast; runs on knit. Each model includes geographic distance.

``` r
mean_vars   <- grep("_mean$",   names(V.table), value = TRUE)
median_vars <- grep("_median$", names(V.table), value = TRUE)
mode_vars   <- grep("_mode$",   names(V.table), value = TRUE)

rf_data <- V.table[, c("CSEdistance", "pix_dist", mean_vars, median_vars, mode_vars)]
stopifnot(sum(!complete.cases(rf_data)) == 0)

plot(rf_data$pix_dist, rf_data$CSEdistance, xlab = "Path length (pixels)", ylab = "CSE")
abline(lm(CSEdistance ~ pix_dist, data = rf_data))
```

![](../figures/knitted_mds/05-mean-v-median-v-mode-1.png)<!-- -->

``` r
# all three summaries together
set.seed(1234)
rf_all <- randomForest(CSEdistance ~ ., data = rf_data, importance = TRUE, ntree = 500)
print(rf_all)
```

    ## 
    ## Call:
    ##  randomForest(formula = CSEdistance ~ ., data = rf_data, importance = TRUE,      ntree = 500) 
    ##                Type of random forest: regression
    ##                      Number of trees: 500
    ## No. of variables tried at each split: 24
    ## 
    ##           Mean of squared residuals: 0.001119129
    ##                     % Var explained: 86.2

``` r
# each summary on its own
set.seed(123438972)
rf_mean   <- randomForest(CSEdistance ~ ., data = rf_data[, c("CSEdistance", "pix_dist", mean_vars)],   ntree = 500, importance = TRUE)
rf_median <- randomForest(CSEdistance ~ ., data = rf_data[, c("CSEdistance", "pix_dist", median_vars)], ntree = 500, importance = TRUE)
rf_mode   <- randomForest(CSEdistance ~ ., data = rf_data[, c("CSEdistance", "pix_dist", mode_vars)],   ntree = 500, importance = TRUE)

# % variance explained
c(all = rf_all$rsq[500], mean = rf_mean$rsq[500],
  median = rf_median$rsq[500], mode = rf_mode$rsq[500]) * 100
```

    ##      all     mean   median     mode 
    ## 86.19984 85.52060 84.86890 84.51402

The mean along least-cost paths performs best; adding medians and modes
does not improve the model and increases the risk of overfitting. The
final model uses means only.

# 2. Correlation structure of the mean environmental predictors (PCA)

``` r
env_means <- V.table[, mean_vars]
colnames(env_means) <- gsub("_mean$", "", colnames(env_means))

pca_res <- prcomp(env_means, scale. = TRUE)
summary(pca_res)
```

    ## Importance of components:
    ##                          PC1    PC2     PC3     PC4     PC5     PC6     PC7
    ## Standard deviation     3.922 1.8929 1.41176 0.92121 0.82331 0.71845 0.60506
    ## Proportion of Variance 0.641 0.1493 0.08304 0.03536 0.02824 0.02151 0.01525
    ## Cumulative Proportion  0.641 0.7903 0.87334 0.90870 0.93694 0.95845 0.97370
    ##                            PC8     PC9    PC10    PC11    PC12    PC13    PC14
    ## Standard deviation     0.54540 0.43062 0.31334 0.12881 0.11472 0.10062 0.07217
    ## Proportion of Variance 0.01239 0.00773 0.00409 0.00069 0.00055 0.00042 0.00022
    ## Cumulative Proportion  0.98610 0.99382 0.99791 0.99860 0.99915 0.99957 0.99979
    ##                           PC15    PC16    PC17    PC18    PC19    PC20     PC21
    ## Standard deviation     0.04574 0.03875 0.02555 0.02099 0.01165 0.01015 0.006646
    ## Proportion of Variance 0.00009 0.00006 0.00003 0.00002 0.00001 0.00000 0.000000
    ## Cumulative Proportion  0.99988 0.99994 0.99997 0.99999 0.99999 1.00000 1.000000
    ##                            PC22      PC23      PC24
    ## Standard deviation     0.004712 0.0004084 2.354e-07
    ## Proportion of Variance 0.000000 0.0000000 0.000e+00
    ## Cumulative Proportion  1.000000 1.0000000 1.000e+00

``` r
# scree plot
ve <- 100 * pca_res$sdev^2 / sum(pca_res$sdev^2)
ggplot(data.frame(PC = seq_along(ve), Var = ve), aes(PC, Var)) +
  geom_line() + geom_point() +
  geom_text(aes(label = sprintf("%.1f", Var)), vjust = -0.6, size = 3) +
  labs(x = "Principal component", y = "Variance explained (%)") +
  theme_classic()
```

![](../figures/knitted_mds/05-pca-env-vars-1.png)<!-- -->

``` r
# variable loadings on PC1 and PC2 (correlation circle)
load <- as.data.frame(pca_res$rotation[, 1:2] %*% diag(pca_res$sdev[1:2]))
names(load) <- c("PC1", "PC2")
load$var <- rownames(pca_res$rotation)
circle <- data.frame(x = cos(seq(0, 2 * pi, length.out = 200)),
                     y = sin(seq(0, 2 * pi, length.out = 200)))
ggplot() +
  geom_path(data = circle, aes(x, y), linewidth = 0.3) +
  geom_segment(data = load, aes(x = 0, y = 0, xend = PC1, yend = PC2),
               arrow = arrow(length = unit(0.15, "cm")), linewidth = 0.3) +
  geom_text(data = load, aes(PC1, PC2, label = var), vjust = -0.5, size = 3) +
  coord_equal(xlim = c(-1, 1), ylim = c(-1, 1)) +
  labs(x = sprintf("PC1 (%.1f%%)", ve[1]), y = sprintf("PC2 (%.1f%%)", ve[2])) +
  theme_classic()
```

![](../figures/knitted_mds/05-pca-env-vars-2.png)<!-- --> Many
predictors are strongly correlated. All are retained in the final model.
Section 7 accounts for the correlations with conditional permutation
importance; section 8 fits a comparison model with a PCA-pruned subset.

# 3. Final model

## Tune and fit (not run on knit)

`tuneRF` chooses `mtry` by out-of-bag error and returns the best model.

``` r
rf_mean_data <- make_model_data(V.table$CSEdistance)

set.seed(92834567)
rf_mean_full_tuned <- tuneRF(
  x = rf_mean_data[, -1],
  y = rf_mean_data$y,
  ntreeTry = 500,
  stepFactor = 1.5,
  improve = 0.01,
  trace = TRUE,
  plot = TRUE,
  doBest = TRUE,
  importance = TRUE
)
save_new(rf_mean_full_tuned, file.path(results_dir, "rf_mean_full_tuned.rds"))
```

## Load the final model

``` r
rf_final <- readRDS(file.path(results_dir, "rf_mean_full_tuned.rds"))
print(rf_final)
```

    ## 
    ## Call:
    ##  randomForest(x = x, y = y, mtry = res[which.min(res[, 2]), 1],      importance = TRUE) 
    ##                Type of random forest: regression
    ##                      Number of trees: 500
    ## No. of variables tried at each split: 12
    ## 
    ##           Mean of squared residuals: 0.001159808
    ##                     % Var explained: 85.7

## Convergence: OOB error across trees (Supplementary Figure S4)

``` r
c(ntree = rf_final$ntree, mtry = rf_final$mtry)
```

    ## ntree  mtry 
    ##   500    12

``` r
plot(rf_final$mse, type = "l", xlab = "Number of Trees", ylab = "OOB MSE")
```

![](../figures/knitted_mds/05-convergence-1.png)<!-- -->

``` r
rf_final$mse[c(100, 200, 300, 400, 500)]
```

    ## [1] 0.001201182 0.001169589 0.001166622 0.001161448 0.001159808

``` r
# % change in OOB MSE from 400 to 500 trees
100 * (rf_final$mse[500] - rf_final$mse[400]) / rf_final$mse[400]
```

    ## [1] -0.1411849

# 4. Projected CSE surface

## Project (not run on knit)

Sampling density is held at `samp_mean` everywhere.

``` r
env <- stack(file.path(data_dir, "processed", "env_stack.grd"))
env$samp_20km <- samp_mean
prediction_raster <- predict(env, rf_final, type = "response")
writeRaster(prediction_raster, file.path(results_dir, "fullRF_CSE.tif"), format = "GTiff", overwrite = FALSE)
```

## Plot predicted CSE

``` r
prediction_raster <- raster(file.path(results_dir, "fullRF_CSE.tif"))
plot(prediction_raster,
     col = viridis::magma(100),
     main = "Predicted CSE Distance",
     axes = FALSE, box = FALSE,
     legend.args = list(text = "CSE", side = 3, line = 1, cex = 1))
add_outlines(prediction_raster, lake_col = "gray20", lwd = 1.2)
```

![](../figures/knitted_mds/05-plot-projection-1.png)<!-- -->

# 5. Predicted connectivity and habitat suitability

Both scaled 0–1; connectivity is the inverse of predicted CSE. Areas
with suitability ≤ 0.05 are masked.

``` r
con_raster <- rast(file.path(results_dir, "fullRF_CSE.tif"))
fao    <- rast(file.path(data_dir, "FAO_fuscipes_2001.tif"))
update <- rast(file.path(data_dir, "SDM_2018update.tif"))

# combine the two suitability layers (maximum of each cell)
fao_crop    <- crop(fao, update)
update_crop <- crop(update, fao_crop)
sdm_raw     <- max(resample(fao_crop, update_crop), update_crop, na.rm = TRUE)

# crop to overlap, mask low suitability, rescale 0-1
sdm <- crop(sdm_raw, con_raster)
con <- crop(con_raster, sdm)
sdm[sdm <= 0.05] <- NA
rescale01 <- function(r) {
  mn <- global(r, "min", na.rm = TRUE)$min
  mx <- global(r, "max", na.rm = TRUE)$max
  (r - mn) / (mx - mn)
}
sdm <- rescale01(sdm)
con <- 1 - rescale01(mask(con, sdm))
```

``` r
# palettes based on Bishop et al.
connectivity_colors <- colorRampPalette(c("#FFFF00", "#FFA500", "#FF4500", "#700E40", "#2E003E"))(100)
suitability_colors  <- colorRampPalette(c("white", "lightblue", "blue4"))(100)

plot(con, col = connectivity_colors,
     main = "Genetic Connectivity (inverse predicted CSE)",
     axes = FALSE, box = FALSE,
     legend.args = list(text = "Connectivity", side = 2, line = 2.5, cex = 0.8))
add_outlines(raster(con))
```

![](../figures/knitted_mds/05-plot-connectivity-suitability-1.png)<!-- -->

``` r
plot(sdm, col = suitability_colors,
     main = "Habitat Suitability",
     axes = FALSE, box = FALSE,
     legend.args = list(text = "Suitability", side = 2, line = 2.5, cex = 0.8))
add_outlines(raster(sdm))
```

![](../figures/knitted_mds/05-plot-connectivity-suitability-2.png)<!-- -->

# 6. Variable importance of the final model

``` r
plot_importance(rf_final, type = 1, title = "Variable Importance of Raw CSE Model")
```

![](../figures/knitted_mds/05-variable-importance-1.png)<!-- -->

``` r
plot_importance(rf_final, type = 2, title = "Variable Importance of Raw CSE Model")
```

![](../figures/knitted_mds/05-variable-importance-2.png)<!-- -->

# 7. Conditional permutation importance

Standard permutation importance (%IncMSE) is inflated for correlated
predictors. Conditional permutation importance (Strobl et al. 2008;
`permimp`, Debeer & Strobl 2020) permutes each predictor only within
groups of similar values of the predictors correlated with it, so it
measures each predictor’s contribution beyond what its correlates
already provide.

`permimp` needs the forest’s in-bag record, which the saved final model
does not keep, so the final model is refit here with the same settings
(`mtry` from the tuned model, 500 trees) and `keep.inbag = TRUE`.

## Compute (not run on knit; install with `install.packages("permimp")`; may take an hour or more)

``` r
library(permimp)

cpi_data <- make_model_data(V.table$CSEdistance)

set.seed(92834567)
rf_cpi <- randomForest(y ~ ., data = cpi_data,
                       mtry = rf_final$mtry, ntree = 500,
                       importance = TRUE, keep.forest = TRUE, keep.inbag = TRUE)
print(rf_cpi)  # should match the final model's performance closely

# threshold = 0.95: predictors whose association with the target predictor
# has p < 0.05 are conditioned on (permimp default)
# do_check = FALSE: skip the interactive "has the data changed?" prompt
# (rf_cpi was fitted just above, on cpi_data, which is unchanged)
cpi_cond   <- permimp(rf_cpi, conditional = TRUE,  threshold = 0.95, progressBar = FALSE, do_check = FALSE)
cpi_uncond <- permimp(rf_cpi, conditional = FALSE, progressBar = FALSE, do_check = FALSE)

cpi_table <- data.frame(
  variable      = names(cpi_cond$values),
  unconditional = cpi_uncond$values[names(cpi_cond$values)],
  conditional   = cpi_cond$values
) %>%
  mutate(rank_unconditional = rank(-unconditional),
         rank_conditional   = rank(-conditional)) %>%
  arrange(rank_conditional)

cpi_file <- file.path(results_dir, "conditional_importance.csv")
if (file.exists(cpi_file)) stop("Exists, not overwritten: ", cpi_file)
write.csv(cpi_table, cpi_file, row.names = FALSE)
```

## Results

``` r
cpi_table <- read.csv(file.path(results_dir, "conditional_importance.csv"))
cpi_table
```

    ##     variable unconditional   conditional rank_unconditional rank_conditional
    ## 1   pix_dist  0.0073998635  2.217872e-07                  1                1
    ## 2  samp_20km  0.0014820608  1.658997e-07                  3                2
    ## 3      BIO15  0.0003530251  5.981499e-08                  8                3
    ## 4       BIO3  0.0016450075  4.270251e-08                  2                4
    ## 5      BIO13  0.0003285760  4.045733e-08                 10                5
    ## 6     BIO19S  0.0002578706  3.478280e-08                 13                6
    ## 7    riv_3km  0.0001361693  3.466940e-08                 25                7
    ## 8      BIO8S  0.0002324168  2.629047e-08                 18                8
    ## 9       BIO7  0.0002489050  1.939569e-08                 14                9
    ## 10      BIO6  0.0005844021  1.704421e-08                  4               10
    ## 11     slope  0.0001578937  1.168851e-08                 23               11
    ## 12    BIO18S  0.0002469800  1.076144e-08                 15               12
    ## 13     BIO9S  0.0003652772  2.785117e-09                  7               13
    ## 14       alt  0.0002690199  2.209089e-09                 11               14
    ## 15      BIO1  0.0001698634  1.966510e-09                 21               15
    ## 16    BIO17S  0.0003481587 -3.889675e-09                  9               16
    ## 17    BIO16S  0.0001633534 -4.672232e-09                 22               17
    ## 18    BIO11S  0.0004562228 -4.946590e-09                  6               18
    ## 19      BIO5  0.0001716969 -6.425075e-09                 20               19
    ## 20     BIO14  0.0005165398 -1.591048e-08                  5               20
    ## 21      BIO2  0.0002622386 -2.076187e-08                 12               21
    ## 22      BIO4  0.0002353757 -2.908448e-08                 17               22
    ## 23    BIO10S  0.0001912578 -4.241430e-08                 19               23
    ## 24     BIO12  0.0001565789 -4.576075e-08                 24               24
    ## 25     lakes  0.0002430515 -4.765749e-08                 16               25

``` r
cpi_long <- rbind(
  data.frame(variable = cpi_table$variable, importance = cpi_table$unconditional, type = "Unconditional"),
  data.frame(variable = cpi_table$variable, importance = cpi_table$conditional,   type = "Conditional")
)
cpi_long$variable <- factor(cpi_long$variable,
                            levels = cpi_table$variable[order(cpi_table$conditional)])

ggplot(cpi_long, aes(x = variable, y = importance, shape = type)) +
  geom_point(size = 3) +
  scale_shape_manual(values = c(Conditional = 16, Unconditional = 1)) +
  coord_flip() +
  scale_x_discrete(labels = label_map) +
  labs(x = NULL, y = "Permutation importance (increase in OOB MSE)", shape = NULL,
       title = "Conditional vs unconditional permutation importance") +
  theme_minimal()
```

![](../figures/knitted_mds/05-plot-conditional-importance-1.png)<!-- -->

``` r
# how much do rankings change?
cor(cpi_table$rank_unconditional, cpi_table$rank_conditional, method = "spearman")
```

    ## [1] 0.4346154

# 8. Comparison model with PCA-pruned predictors

Five less-correlated climate predictors chosen from the PCA (BIO3, BIO4,
BIO7, BIO11S, BIO13) plus the non-climate predictors. Used only for
comparison; the final model keeps all predictors.

``` r
pcapruned_vars <- c("BIO3_mean", "BIO4_mean", "BIO7_mean", "BIO11S_mean", "BIO13_mean",
                    "slope_mean", "alt_mean", "lakes_mean", "riv_3km_mean",
                    "samp_20km_mean", "pix_dist")
d <- make_model_data(V.table$CSEdistance, pcapruned_vars)

set.seed(92834567)
rf_mean_pcapruned_tuned <- tuneRF(
  x = d[, -1], y = d$y,
  ntreeTry = 500, stepFactor = 1.5, improve = 0.01,
  trace = TRUE, plot = TRUE, doBest = TRUE, importance = TRUE
)
save_new(rf_mean_pcapruned_tuned, file.path(results_dir, "rf_mean_pcapruned_tuned.rds"))
```

``` r
rf_pcapruned <- readRDS(file.path(results_dir, "rf_mean_pcapruned_tuned.rds"))
print(rf_pcapruned)
```

    ## 
    ## Call:
    ##  randomForest(x = x, y = y, mtry = res[which.min(res[, 2]), 1],      importance = TRUE) 
    ##                Type of random forest: regression
    ##                      Number of trees: 500
    ## No. of variables tried at each split: 6
    ## 
    ##           Mean of squared residuals: 0.001177704
    ##                     % Var explained: 85.48

``` r
plot_importance(rf_pcapruned, type = 1, title = "Variable Importance of PCA-pruned Model")
```

![](../figures/knitted_mds/05-plot-pcapruned-1.png)<!-- -->

``` r
plot_importance(rf_pcapruned, type = 2, title = "Variable Importance of PCA-pruned Model")
```

![](../figures/knitted_mds/05-plot-pcapruned-2.png)<!-- -->

# 9. Model without the sampling-density predictor

Refits the final model without `samp_20km`, with the same tuning and
seed, then compares performance, variable importance and the projected
surface with the final model. (The final model already holds sampling
density at its mean when projecting; this tests whether sampling layout
shapes the surface indirectly through correlated predictors.) Spatial
evaluation of this surface is in `07`.

## Fit and project (not run on knit)

``` r
nosamp_data <- make_model_data(V.table$CSEdistance, setdiff(final_vars, "samp_20km_mean"))

set.seed(92834567)
rf_nosamp_tuned <- tuneRF(
  x = nosamp_data[, -1], y = nosamp_data$y,
  ntreeTry = 500, stepFactor = 1.5, improve = 0.01,
  trace = TRUE, plot = TRUE, doBest = TRUE, importance = TRUE
)
save_new(rf_nosamp_tuned, file.path(results_dir, "rf_nosamp_tuned.rds"))

env <- stack(file.path(data_dir, "processed", "env_stack.grd"))
writeRaster(predict(env, rf_nosamp_tuned, type = "response"),
            file.path(results_dir, "fullRF_CSE_nosamp.tif"), format = "GTiff", overwrite = FALSE)
```

## Compare with the final model

``` r
rf_nosamp <- readRDS(file.path(results_dir, "rf_nosamp_tuned.rds"))

# performance (out-of-bag)
data.frame(
  model  = c("Final (with sampling density)", "Without sampling density"),
  mtry   = c(rf_final$mtry, rf_nosamp$mtry),
  OOB_MSE = c(tail(rf_final$mse, 1), tail(rf_nosamp$mse, 1)),
  VarExplained = 100 * c(tail(rf_final$rsq, 1), tail(rf_nosamp$rsq, 1))
)
```

    ##                           model mtry     OOB_MSE VarExplained
    ## 1 Final (with sampling density)   12 0.001159808     85.69823
    ## 2      Without sampling density   12 0.001148320     85.83989

``` r
# importance ranks of the shared predictors
imp_final  <- importance(rf_final,  type = 1)[, 1]
imp_nosamp <- importance(rf_nosamp, type = 1)[, 1]
shared <- names(imp_nosamp)
rank_table <- data.frame(
  variable     = shared,
  rank_final   = rank(-imp_final[shared]),
  rank_nosamp  = rank(-imp_nosamp[shared])
) %>% arrange(rank_nosamp)
rank_table
```

    ##          variable rank_final rank_nosamp
    ## pix_dist pix_dist          1           1
    ## BIO13       BIO13          5           2
    ## BIO3         BIO3          3           3
    ## BIO11S     BIO11S          6           4
    ## BIO4         BIO4          4           5
    ## BIO7         BIO7          2           6
    ## riv_3km   riv_3km         11           7
    ## BIO9S       BIO9S         12           8
    ## slope       slope         13           9
    ## BIO16S     BIO16S         14          10
    ## BIO2         BIO2         20          11
    ## BIO14       BIO14         18          12
    ## BIO6         BIO6          7          13
    ## BIO12       BIO12         19          14
    ## BIO1         BIO1         16          15
    ## BIO10S     BIO10S          8          16
    ## BIO15       BIO15         15          17
    ## alt           alt         10          18
    ## BIO5         BIO5         17          19
    ## BIO8S       BIO8S          9          20
    ## lakes       lakes         23          21
    ## BIO18S     BIO18S         24          22
    ## BIO19S     BIO19S         22          23
    ## BIO17S     BIO17S         21          24

``` r
cor(rank_table$rank_final, rank_table$rank_nosamp, method = "spearman")
```

    ## [1] 0.7617391

``` r
plot_importance(rf_nosamp, type = 1, title = "Variable Importance without Sampling Density")
```

![](../figures/knitted_mds/05-compare-nosamp-1.png)<!-- -->

``` r
# projected surfaces: correlation across pixels and maps
surf_final  <- raster(file.path(results_dir, "fullRF_CSE.tif"))
surf_nosamp <- raster(file.path(results_dir, "fullRF_CSE_nosamp.tif"))
both <- na.omit(cbind(values(surf_final), values(surf_nosamp)))
c(pearson  = cor(both[, 1], both[, 2]),
  spearman = cor(both[, 1], both[, 2], method = "spearman"))
```

    ##   pearson  spearman 
    ## 0.9472491 0.9603225

``` r
par(mfrow = c(1, 3))
plot(surf_final,  col = viridis::magma(100), main = "Final model", axes = FALSE, box = FALSE)
plot(surf_nosamp, col = viridis::magma(100), main = "Without sampling density", axes = FALSE, box = FALSE)
plot(surf_nosamp - surf_final, col = rev(RColorBrewer::brewer.pal(11, "RdBu")),
     main = "Difference (without - final)", axes = FALSE, box = FALSE)
```

![](../figures/knitted_mds/05-compare-nosamp-2.png)<!-- -->

``` r
par(mfrow = c(1, 1))
```

# 10. Alternative genetic distance: linearized FST

Refits the final model with linearized FST (FST/(1 − FST), from `01`) as
the response instead of CSE, with the same predictors, tuning and seed,
then compares performance, variable importance and the projected surface
with the CSE model.

## Fit and project (not run on knit)

``` r
fst <- read.csv(file.path(input_dir, "Gff_FST_linearized.csv"))
fst_lin <- fst$FST_lin[match(paste(V.table$Var1, V.table$Var2), paste(fst$site1, fst$site2))]
stopifnot(!anyNA(fst_lin))

fst_data <- make_model_data(fst_lin)

set.seed(92834567)
rf_fstlin_tuned <- tuneRF(
  x = fst_data[, -1], y = fst_data$y,
  ntreeTry = 500, stepFactor = 1.5, improve = 0.01,
  trace = TRUE, plot = TRUE, doBest = TRUE, importance = TRUE
)
save_new(rf_fstlin_tuned, file.path(results_dir, "rf_fstlin_tuned.rds"))

env <- stack(file.path(data_dir, "processed", "env_stack.grd"))
env$samp_20km <- samp_mean
writeRaster(predict(env, rf_fstlin_tuned, type = "response"),
            file.path(results_dir, "fullRF_FSTlin.tif"), format = "GTiff", overwrite = FALSE)
```

## Compare with the CSE model

``` r
rf_fstlin <- readRDS(file.path(results_dir, "rf_fstlin_tuned.rds"))

# performance (out-of-bag); MSE is on each response's own scale, so compare % variance explained
data.frame(
  response     = c("CSE (final)", "Linearized FST"),
  mtry         = c(rf_final$mtry, rf_fstlin$mtry),
  VarExplained = 100 * c(tail(rf_final$rsq, 1), tail(rf_fstlin$rsq, 1))
)
```

    ##         response mtry VarExplained
    ## 1    CSE (final)   12     85.69823
    ## 2 Linearized FST   12     87.09073

``` r
# importance ranks
imp_cse <- importance(rf_final,  type = 1)[, 1]
imp_fst <- importance(rf_fstlin, type = 1)[, 1]
fst_rank_table <- data.frame(
  variable = names(imp_cse),
  rank_CSE = rank(-imp_cse),
  rank_FST = rank(-imp_fst[names(imp_cse)])
) %>% arrange(rank_CSE)
fst_rank_table
```

    ##            variable rank_CSE rank_FST
    ## pix_dist   pix_dist        1        1
    ## samp_20km samp_20km        2        2
    ## BIO7           BIO7        3       15
    ## BIO3           BIO3        4        3
    ## BIO4           BIO4        5       11
    ## BIO13         BIO13        6        5
    ## BIO11S       BIO11S        7        7
    ## BIO6           BIO6        8       10
    ## BIO10S       BIO10S        9        9
    ## BIO8S         BIO8S       10       12
    ## alt             alt       11       25
    ## riv_3km     riv_3km       12        8
    ## BIO9S         BIO9S       13       17
    ## slope         slope       14       14
    ## BIO16S       BIO16S       15       19
    ## BIO15         BIO15       16        6
    ## BIO1           BIO1       17       23
    ## BIO5           BIO5       18       18
    ## BIO14         BIO14       19        4
    ## BIO12         BIO12       20       16
    ## BIO2           BIO2       21       21
    ## BIO17S       BIO17S       22       22
    ## BIO19S       BIO19S       23       24
    ## lakes         lakes       24       13
    ## BIO18S       BIO18S       25       20

``` r
cor(fst_rank_table$rank_CSE, fst_rank_table$rank_FST, method = "spearman")
```

    ## [1] 0.6315385

``` r
plot_importance(rf_fstlin, type = 1, title = "Variable Importance of Linearized FST Model")
```

![](../figures/knitted_mds/05-compare-fstlin-1.png)<!-- -->

``` r
# projected surfaces: correlation across pixels (different units, so compare patterns, not values)
surf_cse <- raster(file.path(results_dir, "fullRF_CSE.tif"))
surf_fst <- raster(file.path(results_dir, "fullRF_FSTlin.tif"))
both <- na.omit(cbind(values(surf_cse), values(surf_fst)))
c(pearson  = cor(both[, 1], both[, 2]),
  spearman = cor(both[, 1], both[, 2], method = "spearman"))
```

    ##   pearson  spearman 
    ## 0.5086759 0.6326160

``` r
par(mfrow = c(1, 2))
plot(surf_cse, col = viridis::magma(100), main = "CSE model", axes = FALSE, box = FALSE)
plot(surf_fst, col = viridis::magma(100), main = "Linearized FST model", axes = FALSE, box = FALSE)
```

![](../figures/knitted_mds/05-compare-fstlin-2.png)<!-- -->

``` r
par(mfrow = c(1, 1))
```

# 11. Alternative response formulations

Two alternatives to raw CSE, each without geographic distance as a
predictor:

- **IBD residuals:** residuals of a linear regression of CSE on path
  length
- **CSE per km:** CSE divided by path length

Each is fitted and projected here; the three surfaces (raw CSE,
residuals, rate) are compared by spatial evaluation in `07`
(Supplementary Table S4).

## Fit and project (not run on knit)

``` r
alt_vars <- setdiff(final_vars, "pix_dist")

env <- stack(file.path(data_dir, "processed", "env_stack.grd"))
env$samp_20km <- samp_mean

# IBD residuals
lm_ibd <- lm(CSEdistance ~ pix_dist, data = V.table)
d <- make_model_data(resid(lm_ibd), alt_vars)
set.seed(92834)
rf_resid_tuned <- tuneRF(
  x = d[, -1], y = d$y,
  ntreeTry = 500, stepFactor = 1.5, improve = 0.01,
  trace = TRUE, plot = TRUE, doBest = TRUE, importance = TRUE
)
save_new(rf_resid_tuned, file.path(results_dir, "rf_residuals.rds"))
writeRaster(predict(env, rf_resid_tuned, type = "response"),
            file.path(results_dir, "fullRF_residuals.tif"), format = "GTiff", overwrite = FALSE)

# CSE per km
d <- make_model_data(V.table$CSEdistance / V.table$pix_dist, alt_vars)
set.seed(9283456)
rf_rate_tuned <- tuneRF(
  x = d[, -1], y = d$y,
  ntreeTry = 500, stepFactor = 1.5, improve = 0.01,
  trace = TRUE, plot = TRUE, doBest = TRUE, importance = TRUE
)
save_new(rf_rate_tuned, file.path(results_dir, "rf_rate.rds"))
writeRaster(predict(env, rf_rate_tuned, type = "response"),
            file.path(results_dir, "fullRF_rate.tif"), format = "GTiff", overwrite = FALSE)
```

## Load and map

``` r
print(readRDS(file.path(results_dir, "rf_residuals.rds")))
```

    ## 
    ## Call:
    ##  randomForest(x = x, y = y, mtry = res[which.min(res[, 2]), 1],      importance = TRUE) 
    ##                Type of random forest: regression
    ##                      Number of trees: 500
    ## No. of variables tried at each split: 12
    ## 
    ##           Mean of squared residuals: 0.001232708
    ##                     % Var explained: 61.08

``` r
print(readRDS(file.path(results_dir, "rf_rate.rds")))
```

    ## 
    ## Call:
    ##  randomForest(x = x, y = y, mtry = res[which.min(res[, 2]), 1],      importance = TRUE) 
    ##                Type of random forest: regression
    ##                      Number of trees: 500
    ## No. of variables tried at each split: 12
    ## 
    ##           Mean of squared residuals: 8.037939e-06
    ##                     % Var explained: 56.64

``` r
for (f in c("fullRF_residuals.tif", "fullRF_rate.tif")) {
  r <- raster(file.path(results_dir, f))
  plot(r, col = viridis::magma(100), main = f, axes = FALSE, box = FALSE)
  add_outlines(r, lake_col = "gray20", lwd = 1.2)
}
```

![](../figures/knitted_mds/05-plot-alt-responses-1.png)<!-- -->![](../figures/knitted_mds/05-plot-alt-responses-2.png)<!-- -->

# 12. River kernel bandwidth sensitivity (Supplementary Table S5)

Refits the final model with river density from 1, 2, 3, 5 and 10 km
bandwidths, holding everything else fixed (including `mtry = 12` from
the tuned final model).

``` r
river_km <- c(1, 2, 3, 5, 10)
base_vars <- setdiff(final_vars, "riv_3km_mean")
riv_order <- sub("riv_3km", "riv", gsub("_mean$", "", final_vars))

# least-cost paths in the same order as V.table
lines_sp <- st_read(file.path(data_dir, "processed", "LC_paths.shp"), quiet = TRUE) %>%
  filter(id %in% V.table$id) %>%
  slice(match(V.table$id, id)) %>%
  as("Spatial")

river_sensitivity <- data.frame(bandwidth_km = river_km, OOB_MSE = NA_real_,
                                VarExplained = NA_real_, River_IncMSE = NA_real_,
                                River_IncNodePurity = NA_real_)

for (j in seq_along(river_km)) {
  k <- river_km[j]
  river_raster <- raster(file.path(data_dir, "processed", paste0("river_kernel_density_", k, "km.tif")))

  # mean river density along each path
  d <- make_model_data(V.table$CSEdistance, base_vars)
  d$riv <- vapply(raster::extract(river_raster, lines_sp), function(x) mean(x, na.rm = TRUE), numeric(1))
  d <- d[, c("y", riv_order)]  # same column order as the final model

  set.seed(92834567)
  rf_k <- randomForest(x = d[, -1], y = d$y, ntree = 500, mtry = 12, importance = TRUE)

  imp <- importance(rf_k)
  river_sensitivity[j, -1] <- c(tail(rf_k$mse, 1), tail(rf_k$rsq, 1) * 100,
                                imp["riv", "%IncMSE"], imp["riv", "IncNodePurity"])
}

write.csv(river_sensitivity, file.path(results_dir, "river_kernel_sensitivity.csv"), row.names = FALSE)
```

``` r
read.csv(file.path(results_dir, "river_kernel_sensitivity.csv"))
```

    ##   bandwidth_km     OOB_MSE VarExplained River_IncMSE River_IncNodePurity
    ## 1            1 0.001149792     85.82173     15.72398           0.1067742
    ## 2            2 0.001152466     85.78877     17.71600           0.1185055
    ## 3            3 0.001150979     85.80710     17.65572           0.1191877
    ## 4            5 0.001144724     85.88423     17.69374           0.1208015
    ## 5           10 0.001156357     85.74078     24.91706           0.1661086

Performance was insensitive to river bandwidth: variance explained
85.74–85.88% and OOB MSE 0.001145–0.001156 across 1–10 km. The 3-km
bandwidth used in the final model performs equivalently.

# 13. Sampling layout: nearest-neighbour distances

For the 67 modelled sites (used to choose the 20-km sampling-density
bandwidth).

``` r
sites <- bind_rows(
  V.table %>% select(site = Var1, lon = long1, lat = lat1),
  V.table %>% select(site = Var2, lon = long2, lat = lat2)
) %>% distinct()

d_km <- units::drop_units(st_distance(st_as_sf(sites, coords = c("lon", "lat"), crs = 4326))) / 1000
diag(d_km) <- NA
nn_km <- apply(d_km, 1, min, na.rm = TRUE)

summary(nn_km)
```

    ##    Min. 1st Qu.  Median    Mean 3rd Qu.    Max. 
    ##   2.142   6.846  15.462  17.584  20.978  67.133

``` r
quantile(nn_km, c(0.25, 0.5, 0.75, 0.9))
```

    ##       25%       50%       75%       90% 
    ##  6.846321 15.462099 20.977966 33.963028

``` r
# most isolated site and its nearest neighbour
i <- which.max(nn_km)
data.frame(site = sites$site[i], nearest_site = sites$site[which.min(d_km[i, ])], distance_km = max(nn_km))
```

    ##    site nearest_site distance_km
    ## 1 51-MF        52-KR    67.13327
