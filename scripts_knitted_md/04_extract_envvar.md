04 Extract environmental variables along least-cost paths
================
Norah Saarman
2026-12-11

- [Inputs](#inputs)
- [Outputs](#outputs)
- [Setup](#setup)
- [1. Build the environmental stack (not run on
  knit)](#1-build-the-environmental-stack-not-run-on-knit)
- [2. Summarize environment along each least-cost path (not run on
  knit)](#2-summarize-environment-along-each-least-cost-path-not-run-on-knit)
- [3. Saved stack and model input
  table](#3-saved-stack-and-model-input-table)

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
  `env_stack_layers.csv`) - environmental stack, used for projection

**Knitting never recomputes or overwrites these files.** Building the
stack (section 1) and extracting along the paths (section 2) are
`eval = FALSE`; if run, every write stops if the file already exists. On
knit, section 3 plots the saved stack and summarizes the saved model
input table.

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

# 1. Build the environmental stack (not run on knit)

``` r
proc <- file.path(data_dir, "processed")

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

Save the stack (not run on knit; stops if the files exist).

``` r
for (f in c("env_stack.grd", "env_stack.tif", "env_stack_layers.csv")) {
  if (file.exists(file.path(proc, f))) stop("Exists, not overwritten: ", f)
}
writeRaster(envstack, file.path(proc, "env_stack.grd"), format = "raster")
writeRaster(envstack, file.path(proc, "env_stack.tif"), format = "GTiff")
write.csv(names(envstack), file.path(proc, "env_stack_layers.csv"))
```

# 2. Summarize environment along each least-cost path (not run on knit)

Mean, median and mode of each layer in `env` along each path, plus path
length (`pix_dist`, the number of 1-km pixels crossed). Not run on knit.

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

Save the model input table (not run on knit; stops if the file exists).

``` r
table_file <- file.path(input_dir, "Gff_cse_envCostPaths.csv")
if (file.exists(table_file)) stop("Exists, not overwritten: ", table_file)
write.csv(res, table_file, row.names = FALSE)
```

# 3. Saved stack and model input table

``` r
envstack <- stack(file.path(data_dir, "processed", "env_stack.grd"))
names(envstack)
```

    ##  [1] "BIO1"      "BIO2"      "BIO3"      "BIO4"      "BIO5"      "BIO6"     
    ##  [7] "BIO7"      "BIO8S"     "BIO9S"     "BIO10S"    "BIO11S"    "BIO12"    
    ## [13] "BIO13"     "BIO14"     "BIO15"     "BIO16S"    "BIO17S"    "BIO18S"   
    ## [19] "BIO19S"    "alt"       "slope"     "riv_3km"   "samp_20km" "lakes"    
    ## [25] "pix_dist"

``` r
plot(envstack, maxnl = nlayers(envstack), axes = FALSE, box = FALSE, frame.plot = FALSE)
```

![](../figures/knitted_mds/04-plot-saved-1.png)<!-- -->

``` r
V.table <- read.csv(file.path(input_dir, "Gff_cse_envCostPaths.csv"))
dim(V.table)                                     # 1,123 pairs (1,091 after removing 50-KB)
```

    ## [1] 1123   82

``` r
sum(V.table$Var1 != "50-KB" & V.table$Var2 != "50-KB")
```

    ## [1] 1091

``` r
summary(V.table[, c("CSEdistance", "pix_dist", grep("_mean$", names(V.table), value = TRUE))])
```

    ##   CSEdistance        pix_dist       BIO1_mean      BIO2_mean    
    ##  Min.   :0.1407   Min.   :  5.0   Min.   :2943   Min.   :29.74  
    ##  1st Qu.:0.3416   1st Qu.:123.0   1st Qu.:2950   1st Qu.:64.98  
    ##  Median :0.3968   Median :221.0   Median :2965   Median :87.64  
    ##  Mean   :0.3994   Mean   :246.3   Mean   :2962   Mean   :77.20  
    ##  3rd Qu.:0.4594   3rd Qu.:345.5   3rd Qu.:2970   3rd Qu.:89.58  
    ##  Max.   :0.6818   Max.   :703.0   Max.   :2986   Max.   :91.16  
    ##    BIO3_mean       BIO4_mean        BIO5_mean      BIO6_mean   
    ##  Min.   :61.83   Min.   : 370.3   Min.   :2971   Min.   :2899  
    ##  1st Qu.:62.79   1st Qu.: 703.4   1st Qu.:3003   1st Qu.:2909  
    ##  Median :63.79   Median :1460.0   Median :3050   Median :2911  
    ##  Mean   :65.22   Mean   :1188.9   Mean   :3032   Mean   :2912  
    ##  3rd Qu.:67.18   3rd Qu.:1586.6   3rd Qu.:3056   3rd Qu.:2914  
    ##  Max.   :75.20   Max.   :1695.9   Max.   :3074   Max.   :2931  
    ##    BIO7_mean        BIO8S_mean       BIO9S_mean      BIO10S_mean   
    ##  Min.   : 46.83   Min.   : 60.75   Min.   : 57.09   Min.   :140.7  
    ##  1st Qu.: 93.83   1st Qu.: 73.75   1st Qu.:104.89   1st Qu.:187.8  
    ##  Median :139.91   Median : 85.49   Median :116.67   Median :201.7  
    ##  Mean   :119.93   Mean   : 96.64   Mean   :117.61   Mean   :205.3  
    ##  3rd Qu.:142.98   3rd Qu.:123.50   3rd Qu.:130.43   3rd Qu.:218.7  
    ##  Max.   :145.81   Max.   :143.51   Max.   :177.51   Max.   :301.4  
    ##   BIO11S_mean       BIO12_mean     BIO13_mean      BIO14_mean    
    ##  Min.   : 44.40   Min.   :1162   Min.   :249.4   Min.   : 6.667  
    ##  1st Qu.: 86.23   1st Qu.:1353   1st Qu.:299.2   1st Qu.: 8.012  
    ##  Median :102.54   Median :1473   Median :324.9   Median :14.139  
    ##  Mean   :105.12   Mean   :1467   Mean   :323.3   Mean   :21.795  
    ##  3rd Qu.:121.44   3rd Qu.:1588   3rd Qu.:341.5   3rd Qu.:36.827  
    ##  Max.   :176.07   Max.   :1902   Max.   :449.5   Max.   :46.785  
    ##    BIO15_mean     BIO16S_mean    BIO17S_mean    BIO18S_mean    BIO19S_mean  
    ##  Min.   :60.46   Min.   :2946   Min.   :2938   Min.   :2942   Min.   :2939  
    ##  1st Qu.:67.81   1st Qu.:2954   1st Qu.:2944   1st Qu.:2947   1st Qu.:2945  
    ##  Median :73.85   Median :2975   Median :2951   Median :2959   Median :2952  
    ##  Mean   :73.47   Mean   :2969   Mean   :2951   Mean   :2957   Mean   :2952  
    ##  3rd Qu.:78.64   3rd Qu.:2980   3rd Qu.:2955   3rd Qu.:2965   3rd Qu.:2956  
    ##  Max.   :91.98   Max.   :2995   Max.   :2972   Max.   :2983   Max.   :2972  
    ##     alt_mean        slope_mean      riv_3km_mean       samp_20km_mean     
    ##  Min.   : 677.8   Min.   :0.5891   Min.   :5.345e-14   Min.   :1.046e-12  
    ##  1st Qu.:1005.8   1st Qu.:1.3223   1st Qu.:1.375e-12   1st Qu.:7.719e-12  
    ##  Median :1069.4   Median :1.6693   Median :1.671e-12   Median :9.977e-12  
    ##  Mean   :1060.2   Mean   :1.8656   Mean   :1.698e-12   Mean   :1.027e-11  
    ##  3rd Qu.:1150.3   3rd Qu.:2.2958   3rd Qu.:1.975e-12   3rd Qu.:1.219e-11  
    ##  Max.   :1303.2   Max.   :8.3086   Max.   :5.372e-12   Max.   :2.772e-11  
    ##    lakes_mean     
    ##  Min.   :0.00000  
    ##  1st Qu.:0.00000  
    ##  Median :0.00000  
    ##  Mean   :0.03541  
    ##  3rd Qu.:0.04189  
    ##  Max.   :0.69231
