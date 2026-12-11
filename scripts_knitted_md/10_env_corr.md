10 Local correlations between environmental predictors and connectivity
================
Norah Saarman
2026-12-11

- [Overview](#overview)
- [Inputs](#inputs)
- [Outputs (in `results_dir`)](#outputs-in-results_dir)
- [Setup](#setup)
- [1. Predictor selection](#1-predictor-selection)
- [2. Connectivity within suitable
  habitat](#2-connectivity-within-suitable-habitat)
- [3. Local correlations, all environmental predictors (computed only
  for predictors not yet
  saved)](#3-local-correlations-all-environmental-predictors-computed-only-for-predictors-not-yet-saved)
- [4. Shared map settings](#4-shared-map-settings)
- [5. Figure 3: variable importance (a) and post hoc maps (b), two files
  combined by
  hand](#5-figure-3-variable-importance-a-and-post-hoc-maps-b-two-files-combined-by-hand)
- [6. Supplementary Figure S8: all environmental
  predictors](#6-supplementary-figure-s8-all-environmental-predictors)

RStudio Configuration: - **R version:** R 4.4.0 (Geospatial packages) -
**Number of cores:** 4 (up to 32 available) - **Account:** saarman-np -
**Partition:** saarman-np (now auto allows multiple simultaneous jobs) -
**Memory per job:** 100G (cluster limit: 1000G total; avoid exceeding
half)

# Overview

Exploratory, post hoc maps of where environmental predictors are locally
associated with predicted genetic connectivity (Figure 3b; Supplementary
Figure S8). For each environmental predictor, Pearson’s r between the
predictor and predicted connectivity is calculated in a 21 × 21-pixel
sliding window. Connectivity is the inverse of predicted CSE, scaled
0–1, within suitable habitat (suitability \> 0.05). Positive values:
locally, higher predictor values coincide with higher predicted
connectivity; negative values: with lower connectivity. These are
descriptive associations, not tests of mechanism.

Figure 3 shows (a) conditional permutation importance of all
environmental predictors (final CSE model, from `05`) and (b) maps of
three predictors chosen by a fixed rule (section 1): ranked by
conditional importance, keeping each only if \|r\| \<= 0.7 with every
predictor already kept, until three are kept. Supplementary Figure S8
maps all environmental predictors, in order of conditional importance.

**Knitting never overwrites results.** Each predictor’s raster and
local-correlation raster are saved as their own file in
`results_dir/localcorr/` and computed only if that file is missing
(first knit only); later knits read the saved rasters. Publication
figures are written only if they do not exist yet.

# Inputs

- `results_dir/conditional_importance.csv` - conditional permutation
  importance of the final CSE model, from `05`
- `../input/Gff_cse_envCostPaths.csv` - model table (path-mean predictor
  values), from `04`
- `results_dir/fullRF_CSE.tif` - projected CSE surface, from `05`
- `data_dir/FAO_fuscipes_2001.tif`, `data_dir/SDM_2018update.tif` -
  habitat suitability
- `data_dir/processed/env_stack.grd` - environmental stack, from `04`
- `data_dir/raw/UGA_adm0.shp`, `data_dir/raw/Uganda_lakes_shape.shp` -
  outlines for maps

# Outputs (in `results_dir`)

- `predictor_selection_fig3.csv` - ranking of environmental predictors
  and the three mapped in Figure 3b
- `localcorr/predictor_<var>.tif`, `localcorr/localcorr_<var>.tif` -
  predictor and local-correlation rasters, all environmental predictors
- `figures_pub/Fig3a_conditional_importance.pdf`,
  `figures_pub/Fig3b_raw_and_localcorr.png` (same height) - Figure 3
  panels, placed side by side
- `figures_pub/FigS8_env_raw_and_localcorr_p1.png` … `_p4.png` - all
  environmental predictors, six per page

# Setup

``` r
library(raster)
library(sf)
library(ggplot2)

project_dir <- "/uufs/chpc.utah.edu/common/home/saarman-group1/uganda-tsetse-LG"
data_dir    <- file.path(project_dir, "data")
raw_dir     <- file.path(data_dir, "raw")
results_dir <- file.path(project_dir, "results")
fig_dir     <- file.path(results_dir, "figures_pub")
lc_dir      <- file.path(results_dir, "localcorr")

n_select    <- 3     # predictors mapped in Figure 3b
max_r       <- 0.7   # maximum |r| with an already-selected predictor
window_size <- 21    # pixels per side of the sliding window

# local correlations: blue-white-red, fixed at -1 to 1 so all panels are comparable
# (distinct from the blue-gold-brown palette used for predictor values)
corr_cols <- colorRampPalette(c("#053061", "#2166AC", "#4393C3", "#92C5DE", "#F7F7F7",
                                "#F4A582", "#D6604D", "#B2182B", "#67001F"))(100)
corr_zlim <- c(-1, 1)
```

# 1. Predictor selection

Environmental predictors only (path length `pix_dist` and sampling
density `samp_20km` are excluded), ranked by conditional permutation
importance; a predictor is kept for Figure 3b only if \|r\| \<= 0.7
(across site pairs, path means) with every predictor already kept.

``` r
cpi <- read.csv(file.path(results_dir, "conditional_importance.csv"))
V   <- read.csv("../input/Gff_cse_envCostPaths.csv")
V   <- V[V$Var1 != "50-KB" & V$Var2 != "50-KB", ]

cpi_env <- cpi[!cpi$variable %in% c("pix_dist", "samp_20km"), ]
cpi_env <- cpi_env[order(-cpi_env$conditional), ]
r <- cor(V[, paste0(cpi_env$variable, "_mean")])
dimnames(r) <- list(cpi_env$variable, cpi_env$variable)

selected <- character(0)
for (v in cpi_env$variable) {
  if (length(selected) == 0 || all(abs(r[v, selected]) <= max_r)) selected <- c(selected, v)
  if (length(selected) == n_select) break
}
fig3_vars <- selected                # Figure 3b
s8_vars   <- cpi_env$variable        # Figure S8: all environmental predictors, by conditional importance

cpi_env$selected <- cpi_env$variable %in% selected
cpi_env$max_abs_r_with_selected <- sapply(cpi_env$variable, function(v) {
  others <- setdiff(selected, v)
  round(max(abs(r[v, others])), 2)
})
cpi_env[, c("variable", "conditional", "rank_conditional", "rank_unconditional",
            "max_abs_r_with_selected", "selected")]
```

    ##    variable   conditional rank_conditional rank_unconditional
    ## 3     BIO15  5.981499e-08                3                  8
    ## 4      BIO3  4.270251e-08                4                  2
    ## 5     BIO13  4.045733e-08                5                 10
    ## 6    BIO19S  3.478280e-08                6                 13
    ## 7   riv_3km  3.466940e-08                7                 25
    ## 8     BIO8S  2.629047e-08                8                 18
    ## 9      BIO7  1.939569e-08                9                 14
    ## 10     BIO6  1.704421e-08               10                  4
    ## 11    slope  1.168851e-08               11                 23
    ## 12   BIO18S  1.076144e-08               12                 15
    ## 13    BIO9S  2.785117e-09               13                  7
    ## 14      alt  2.209089e-09               14                 11
    ## 15     BIO1  1.966510e-09               15                 21
    ## 16   BIO17S -3.889675e-09               16                  9
    ## 17   BIO16S -4.672232e-09               17                 22
    ## 18   BIO11S -4.946590e-09               18                  6
    ## 19     BIO5 -6.425075e-09               19                 20
    ## 20    BIO14 -1.591048e-08               20                  5
    ## 21     BIO2 -2.076187e-08               21                 12
    ## 22     BIO4 -2.908448e-08               22                 17
    ## 23   BIO10S -4.241430e-08               23                 19
    ## 24    BIO12 -4.576075e-08               24                 24
    ## 25    lakes -4.765749e-08               25                 16
    ##    max_abs_r_with_selected selected
    ## 3                     0.61     TRUE
    ## 4                     0.61     TRUE
    ## 5                     0.30     TRUE
    ## 6                     0.89    FALSE
    ## 7                     0.30    FALSE
    ## 8                     0.85    FALSE
    ## 9                     0.81    FALSE
    ## 10                    0.56    FALSE
    ## 11                    0.52    FALSE
    ## 12                    0.89    FALSE
    ## 13                    0.70    FALSE
    ## 14                    0.82    FALSE
    ## 15                    0.87    FALSE
    ## 16                    0.89    FALSE
    ## 17                    0.85    FALSE
    ## 18                    0.83    FALSE
    ## 19                    0.83    FALSE
    ## 20                    0.87    FALSE
    ## 21                    0.75    FALSE
    ## 22                    0.89    FALSE
    ## 23                    0.77    FALSE
    ## 24                    0.77    FALSE
    ## 25                    0.44    FALSE

``` r
round(r[selected, selected], 2)
```

    ##       BIO15  BIO3 BIO13
    ## BIO15  1.00 -0.61  0.17
    ## BIO3  -0.61  1.00  0.30
    ## BIO13  0.17  0.30  1.00

``` r
fig3_vars
```

    ## [1] "BIO15" "BIO3"  "BIO13"

``` r
sel_file <- file.path(results_dir, "predictor_selection_fig3.csv")
if (!file.exists(sel_file)) write.csv(cpi_env, sel_file, row.names = FALSE)
```

# 2. Connectivity within suitable habitat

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

# 3. Local correlations, all environmental predictors (computed only for predictors not yet saved)

On the first knit this computes every predictor whose file is missing
(23 in all; predictors already saved are skipped). Later knits only read
the files.

``` r
pred_file <- function(v) file.path(lc_dir, paste0("predictor_", v, ".tif"))
corr_file <- function(v) file.path(lc_dir, paste0("localcorr_", v, ".tif"))
to_compute <- s8_vars[!file.exists(corr_file(s8_vars))]
to_compute   # empty: everything is read from saved files
```

    ## character(0)

``` r
dir.create(lc_dir, showWarnings = FALSE)
env <- stack(file.path(data_dir, "processed", "env_stack.grd"))

for (v in to_compute) {
  # predictor aligned and masked to the connectivity surface
  pred <- crop(env[[v]], conn)
  if (!compareRaster(pred, conn, extent = TRUE, rowcol = TRUE, crs = TRUE, res = TRUE,
                     stopiffalse = FALSE)) {
    pred <- resample(pred, conn, method = "bilinear")
  }
  pred <- mask(pred, conn)
  # local Pearson correlation with connectivity in a 21 x 21 window
  lc <- raster::corLocal(x = pred, y = conn, method = "pearson", ngb = window_size)
  lc <- mask(crop(lc, conn), conn)
  writeRaster(pred, pred_file(v), overwrite = FALSE)
  writeRaster(lc, corr_file(v), overwrite = FALSE)
}
```

# 4. Shared map settings

``` r
predictor_rasters <- lapply(setNames(s8_vars, s8_vars), function(v) raster(pred_file(v)))
cor_rasters       <- lapply(setNames(s8_vars, s8_vars), function(v) raster(corr_file(v)))

uganda <- st_read(file.path(raw_dir, "UGA_adm0.shp"), quiet = TRUE)
lakes  <- st_read(file.path(raw_dir, "Uganda_lakes_shape.shp"), quiet = TRUE)

pred_cols <- colorRampPalette(c("blue4", "deepskyblue3", "#8db4c9", "white",
                                "gold", "darkorange", "#924532"))(100)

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
# two-line row labels for the maps
map_label <- sub(" \\(", "\n(", label_map)
names(map_label) <- names(label_map)

# legend titles for predictor values (blank where the unit is not given here)
value_unit <- setNames(rep("", length(label_map)), names(label_map))
value_unit[c("BIO12", "BIO13", "BIO14", "BIO8S", "BIO9S", "BIO10S", "BIO11S")] <- "mm"   # BIO8S-11S are precipitation (see note above)
value_unit[c("BIO1", "BIO5", "BIO6", "BIO16S", "BIO17S", "BIO18S", "BIO19S")] <- "K x 10"   # CHELSA V1.2.1 temperatures
value_unit[c("BIO2", "BIO7")] <- "°C x 10"
value_unit[c("BIO3", "BIO15")] <- "%"
value_unit["alt"] <- "m"

# one row per predictor: values (left), local correlation with connectivity (right)
draw_map_rows <- function(vars, panel_tag = NULL) {
  n <- length(vars)
  par(mfrow = c(n, 2), mar = c(0.5, 0.5, 0.5, 4.5), oma = c(0, 6.5, 3.5, 0))
  add_outlines <- function() {
    plot(st_geometry(lakes), col = "black", border = NA, add = TRUE)
    plot(st_geometry(uganda), border = "grey20", lwd = 0.3, add = TRUE)
  }
  for (v in vars) {
    plot(predictor_rasters[[v]], col = pred_cols, axes = FALSE, box = FALSE,
         smallplot = c(0.84, 0.87, 0.15, 0.85),
         legend.args = list(text = value_unit[[v]], side = 3, line = 0.4, cex = 0.75))
    add_outlines()
    plot(cor_rasters[[v]], col = corr_cols, zlim = corr_zlim, axes = FALSE, box = FALSE,
         smallplot = c(0.84, 0.87, 0.15, 0.85),
         legend.args = list(text = "r", side = 3, line = 0.4, cex = 0.75))
    add_outlines()
  }
  for (i in seq_len(n)) {
    mtext(map_label[[vars[i]]], side = 2, outer = TRUE, line = 1.2, at = 1 - (i - 0.5) / n,
          cex = 0.8, font = 2)
  }
  mtext("Predictor value", side = 3, outer = TRUE, line = 0.3, at = 0.25, cex = 0.85, font = 2)
  mtext("Local correlation with connectivity", side = 3, outer = TRUE, line = 0.3, at = 0.75,
        cex = 0.85, font = 2)
  if (!is.null(panel_tag)) mtext(panel_tag, side = 3, outer = TRUE, line = 1.8, at = 0, adj = 0,
                                 cex = 0.85, font = 2)
}

fig3_height <- 2.9 * length(fig3_vars) + 0.7
```

# 5. Figure 3: variable importance (a) and post hoc maps (b), two files combined by hand

Layout after Bishop et al. (2021, Figure 5). (a) Conditional permutation
importance (final CSE model, from `05`) of all environmental predictors;
black: mapped in (b). Geographic distance and sampling density, and
%IncMSE across LOPOCV folds, are in the supplementary importance figure
from `08`. (b) One row per mapped predictor; left: predictor values;
right: local Pearson correlation with predicted connectivity (21 ×
21-pixel window). White: suitability \<= 0.05 (excluded); black: lakes.

``` r
fig3_data <- cpi_env
fig3_data$variable <- factor(fig3_data$variable,
                             levels = fig3_data$variable[order(fig3_data$conditional)])
fig3_data$mapped <- factor(ifelse(fig3_data$variable %in% fig3_vars, "Mapped in b", "Not mapped"),
                           levels = c("Mapped in b", "Not mapped"))

p_fig3a <- ggplot(fig3_data, aes(x = conditional * 1e8, y = variable)) +
  geom_vline(xintercept = 0, color = "grey60") +
  geom_segment(aes(x = 0, xend = conditional * 1e8, yend = variable, color = mapped), linewidth = 0.6) +
  geom_point(aes(color = mapped, shape = mapped), size = 2.6) +
  scale_color_manual(values = c("black", "grey60")) +
  scale_shape_manual(values = c(16, 1)) +
  scale_y_discrete(labels = label_map) +
  labs(title = "(a) Variable importance",
       x = expression("Conditional permutation importance (" * 10^-8 * ")"), y = NULL,
       color = NULL, shape = NULL) +
  theme_minimal() +
  theme(legend.position = "none", panel.grid.major.y = element_blank(),
        plot.title = element_text(face = "bold", size = 11))
p_fig3a
```

![](../figures/knitted_mds/10-fig3a-1.png)<!-- -->

``` r
fig3a_file <- file.path(fig_dir, "Fig3a_conditional_importance.pdf")
if (!file.exists(fig3a_file)) ggsave(fig3a_file, plot = p_fig3a, width = 5, height = fig3_height, bg = "white")
```

``` r
draw_map_rows(fig3_vars, panel_tag = "(b)")
```

![](../figures/knitted_mds/10-fig3b-1.png)<!-- -->

``` r
fig3b_file <- file.path(fig_dir, "Fig3b_raw_and_localcorr.png")
if (!file.exists(fig3b_file)) {
  png(fig3b_file, width = 6.4, height = fig3_height, units = "in", res = 600)
  draw_map_rows(fig3_vars, panel_tag = "(b)")
  dev.off()
}
```

# 6. Supplementary Figure S8: all environmental predictors

Same layout as Figure 3b, in order of conditional importance, six
predictors per page.

``` r
pages <- split(s8_vars, ceiling(seq_along(s8_vars) / 6))
for (k in seq_along(pages)) {
  draw_map_rows(pages[[k]])
  f <- file.path(fig_dir, sprintf("FigS8_env_raw_and_localcorr_p%d.png", k))
  if (!file.exists(f)) {
    png(f, width = 6.4, height = 2.9 * length(pages[[k]]) + 0.7, units = "in", res = 300)
    draw_map_rows(pages[[k]])
    dev.off()
  }
}
```

![](../figures/knitted_mds/10-figS8-1.png)<!-- -->![](../figures/knitted_mds/10-figS8-2.png)<!-- -->![](../figures/knitted_mds/10-figS8-3.png)<!-- -->![](../figures/knitted_mds/10-figS8-4.png)<!-- -->
