Extract environmental variables along paths
================
Norah Saarman
2026-12-10

- [Inputs](#inputs)
- [Outputs](#outputs)
- [Setup](#setup)
- [1. Current environmental stack](#1-current-environmental-stack)
- [2. Future (RCP 4.5, 2041–2060) environmental
  stack](#2-future-rcp-45-20412060-environmental-stack)
- [3. Summarize environment along each least-cost
  path](#3-summarize-environment-along-each-least-cost-path)

RStudio Configuration: - **R version:** R 4.4.0 (Geospatial packages) -
**Number of cores:** 4 (up to 32 available) - **Account:** saarman-np -
**Partition:** saarman-np (now auto allows multiple simultaneous jobs) -
**Memory per job:** 100G (cluster limit: 1000G total; avoid exceeding
half)

# Inputs

- `../input/Gff_11loci_68sites_cse.csv` - pairwise CSE table with site
  coordinates
- `data_dir/processed/LC_paths.shp` - least-cost paths between site
  pairs, from `03_least-cost-lakes.Rmd`
- `data_dir/processed/UgandaBiovarsQuartersAllYears.tif` - standard
  bioclimatic variables BIO1–BIO19 (2008–2013 mean)
- `data_dir/processed/UgandaBiovarsSeasonalAllYears.tif` - seasonal
  bioclimatic variables BIO8S–11S, BIO16S–19S, from
  `00_BIOCLIM_Uganda.R`
- `data_dir/forecasts/UgandaBiovarsFuture.tif`,
  `UgandaBiovarsSeasonalFuture.tif` - the same for RCP 4.5, 2041–2060
- `data_dir/processed/altitude_1KMmedian_MERIT_UgandaClip.tif` - median
  elevation, 1 km (MERIT DEM)
- `data_dir/processed/slope_1KMmedian_MERIT_UgandaClip.tif` - median
  slope, 1 km (MERIT DEM)
- `data_dir/processed/river_kernel_density_3km.tif` - river + lake-edge
  density, 3 km bandwidth, from `02_prepare_rasters.Rmd`
- `data_dir/processed/sample_kernel_density_20km.tif` - sampling
  density, 20 km bandwidth, from `02`
- `data_dir/processed/lake_binary.tif` - lake mask (1 = water, 0 =
  land), from `02`
- `data_dir/processed/geo_dist_uniform.tif` - uniform surface (all 1)
  for path length, from `02`

# Outputs

- `../input/Gff_cse_envCostPaths.csv` - the model input: CSE table plus
  `pix_dist` (path length in pixels) and the mean, median and mode of
  each environmental layer along each least-cost path
- `data_dir/processed/env_stack.grd` (and `.tif`,
  `env_stack_layers.csv`) - current environmental stack, used for
  projection
- `data_dir/processed/env_stack_RCP4_5.grd` (and `.tif`,
  `env_stack_layers_RCP4_5.csv`) - RCP 4.5 stack, used for projection

All writing chunks are `eval = FALSE`: these files already exist, so
knitting only builds the stacks in memory and plots them.

# Setup

``` r
library(raster)
library(sp)
library(sf)
library(foreach)
library(doParallel)

# base directories
data_dir  <- "/uufs/chpc.utah.edu/common/home/saarman-group1/uganda-tsetse-LG/data"
input_dir <- "../input"

# pairwise CSE table with site coordinates (same row order as LC_paths.shp)
G.table <- read.csv(file.path(input_dir, "Gff_11loci_68sites_cse.csv"), header = TRUE)

# WGS84
crs_geo <- "+proj=longlat +datum=WGS84 +no_defs"

# most common value (ignoring NA)
get_mode <- function(x) {
  ux <- unique(x[!is.na(x)])
  ux[which.max(tabulate(match(x, ux)))]
}

# read one raster, set CRS and layer name
load_layer <- function(file, name) {
  r <- raster(file)
  crs(r) <- crs_geo
  names(r) <- name
  r
}

# combine standard and seasonal bioclim layers in model order:
# BIO1-7, BIO8S-11S, BIO12-15, BIO16S-19S
load_bioclim <- function(quarters_file, seasonal_file) {
  q <- stack(quarters_file)
  crs(q) <- crs_geo
  names(q) <- paste0("BIO", 1:19)
  s <- stack(seasonal_file)
  crs(s) <- crs_geo
  names(s) <- c(paste0("BIO", 8:11, "S"), paste0("BIO", 16:19, "S"))
  stack(q[[1:7]], s[[1:4]], q[[12:15]], s[[5:8]])
}
```

# 1. Current environmental stack

``` r
proc <- file.path(data_dir, "processed")

# layers that are the same for current and future climate
altitude   <- load_layer(file.path(proc, "altitude_1KMmedian_MERIT_UgandaClip.tif"), "alt")
slope      <- load_layer(file.path(proc, "slope_1KMmedian_MERIT_UgandaClip.tif"), "slope")
rivers     <- load_layer(file.path(proc, "river_kernel_density_3km.tif"), "riv_3km")
kernel     <- load_layer(file.path(proc, "sample_kernel_density_20km.tif"), "samp_20km")
lakeRaster <- load_layer(file.path(proc, "lake_binary.tif"), "lakes")
geo_dist   <- load_layer(file.path(proc, "geo_dist_uniform.tif"), "pix_dist")

bioclim <- load_bioclim(file.path(proc, "UgandaBiovarsQuartersAllYears.tif"),
                        file.path(proc, "UgandaBiovarsSeasonalAllYears.tif"))

# layers summarized along paths
env <- stack(bioclim, altitude, slope, rivers, kernel, lakeRaster)

# full stack for projection (adds the uniform distance layer)
envstack <- stack(env, geo_dist)

plot(envstack, maxnl = nlayers(envstack), axes = FALSE, box = FALSE, frame.plot = FALSE)
```

![](../figures/knitted_mds/04-rasters-1.png)<!-- -->

Save the current stack (not run on knit).

``` r
writeRaster(envstack, file.path(proc, "env_stack.grd"), format = "raster", overwrite = FALSE)
writeRaster(envstack, file.path(proc, "env_stack.tif"), format = "GTiff",  overwrite = FALSE)
write.csv(names(envstack), file.path(proc, "env_stack_layers.csv"))
```

# 2. Future (RCP 4.5, 2041–2060) environmental stack

Only the climate layers change. Uses separate object names so the
extraction in section 3 always uses current climate.

``` r
bioclim_future <- load_bioclim(file.path(data_dir, "forecasts", "UgandaBiovarsFuture.tif"),
                               file.path(data_dir, "forecasts", "UgandaBiovarsSeasonalFuture.tif"))

envstack_future <- stack(bioclim_future, altitude, slope, rivers, kernel, lakeRaster, geo_dist)

# match extent and mask of the current stack
envBase <- stack(file.path(proc, "env_stack.grd"))
envstack_future <- crop(envstack_future, envBase)
envstack_future <- mask(envstack_future, envBase)

plot(envstack_future, maxnl = nlayers(envstack_future), axes = FALSE, box = FALSE, frame.plot = FALSE)
```

![](../figures/knitted_mds/04-forecast-rasters-1.png)<!-- -->

Save the future stack (not run on knit).

``` r
writeRaster(envstack_future, file.path(proc, "env_stack_RCP4_5.grd"), format = "raster", overwrite = FALSE)
writeRaster(envstack_future, file.path(proc, "env_stack_RCP4_5.tif"), format = "GTiff",  overwrite = FALSE)
write.csv(names(envstack_future), file.path(proc, "env_stack_layers_RCP4_5.csv"))
```

# 3. Summarize environment along each least-cost path

Mean, median and mode of each layer in `env` (current climate) along
each path, plus path length (`pix_dist`, the number of 1-km pixels
crossed). Not run on knit.

``` r
lines_sf <- st_read(file.path(proc, "LC_paths.shp"), quiet = TRUE)
lines_sldf <- as(lines_sf, "Spatial")

cl <- makeCluster(4)
registerDoParallel(cl)

# mean, median, mode of each env layer along each path
env_summ <- foreach(i = seq_len(length(lines_sldf)),
                    .combine = rbind,
                    .packages = "raster") %dopar% {
  vals <- extract(env, lines_sldf[i, ])[[1]]
  means   <- colMeans(vals, na.rm = TRUE)
  medians <- apply(vals, 2, median, na.rm = TRUE)
  modes   <- apply(vals, 2, get_mode)
  data.frame(t(c(means, medians, modes)))
}

# path length in pixels
pix_dist <- foreach(i = seq_len(length(lines_sldf)),
                    .combine = c,
                    .packages = "raster") %dopar% {
  sum(extract(geo_dist, lines_sldf[i, ])[[1]], na.rm = TRUE)
}

stopCluster(cl)

colnames(env_summ) <- c(paste0(names(env), "_mean"),
                        paste0(names(env), "_median"),
                        paste0(names(env), "_mode"))

# LC_paths.shp rows are in the same order as G.table (built from it in 03)
res <- cbind(G.table, pix_dist = pix_dist, env_summ)
head(res)
```

Save the model input table (not run on knit).

``` r
write.csv(res, file.path(input_dir, "Gff_cse_envCostPaths.csv"), row.names = FALSE)
```
