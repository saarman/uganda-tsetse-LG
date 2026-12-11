02 Prepare rasters: sampling density, river density, lakes
================
Norah Saarman
2026-12-11

- [1. Setup](#1-setup)
- [Inputs](#inputs)
- [Outputs](#outputs)
- [2. Spacing of sampling sites (choice of the sampling-density
  bandwidth)](#2-spacing-of-sampling-sites-choice-of-the-sampling-density-bandwidth)
- [3. Sampling Kernel Density](#3-sampling-kernel-density)
- [4. River (and Lake Edge) Kernel
  Density](#4-river-and-lake-edge-kernel-density)
- [5. Lake binary mask (using
  target_lakes)](#5-lake-binary-mask-using-target_lakes)
- [6. Uniform geographic distance
  layer](#6-uniform-geographic-distance-layer)
- [7. Saved layers used in all
  analyses](#7-saved-layers-used-in-all-analyses)
- [8. Sampling density vs habitat
  suitability](#8-sampling-density-vs-habitat-suitability)

RStudio Configuration:  
- **R version:** R 4.4.0 (Geospatial packages)  
- **Number of cores:** 4 (up to 32 available)  
- **Account:** saarman-np  
- **Partition:** saarman-np (now auto allows multiple simultaneous
jobs)  
- **Memory per job:** 100G (cluster limit: 1000G total; avoid exceeding
half)

# 1. Setup

``` r
# load only required packages
library(raster)
library(sf)
library(terra)
library(KernSmooth)
library(units)
library(future.apply)

# define data directory
data_dir <- "/uufs/chpc.utah.edu/common/home/saarman-group1/uganda-tsetse-LG/data"

# define coordinate reference system
crs_geo <- 4326     # EPSG code for WGS84

# Read template raster for extent and projection
pixels_raster <- raster(file.path(data_dir, "raw/slope_1KMmedian_MERIT_UgandaClip.tif"))

ext(pixels_raster)  # 28.6, 35.4, -1.5, 4.73 (xmin, xmax, ymin, ymax)

# kernel densities are computed in metres (equidistant conic projection), then
# projected back to WGS84 on the template grid
eqd_crs <- "+proj=eqdc +lat_0=39 +lon_0=-96 +lat_1=33 +lat_2=45 +datum=NAD83 +units=m"
proj_temp <- terra::project(terra::rast(pixels_raster), eqd_crs, res = 1000)
ext_m     <- terra::ext(proj_temp)

kernel_density <- function(coords_m, bandwidth_km, layer_name) {
  est <- bkde2D(coords_m,
                bandwidth = rep(bandwidth_km * 1000, 2),
                gridsize  = c(nrow(proj_temp), ncol(proj_temp)),
                range.x   = list(c(ext_m$xmin, ext_m$xmax), c(ext_m$ymin, ext_m$ymax)))
  kd <- raster(list(x = est$x1, y = est$x2, z = est$fhat), crs = eqd_crs)
  kd <- projectRaster(kd, crs = crs(pixels_raster), res = res(pixels_raster))
  kd <- resample(kd, pixels_raster, method = "bilinear")
  crs(kd) <- crs(pixels_raster)
  names(kd) <- layer_name
  kd
}
```

# Inputs

- `../input/Gff_11loci_68sites_cse.csv` (CSV with pairwise CSE distances
  and coordinates (long1, lat1, long2, lat2))
- `../data_dir/raw/slope_1KMmedian_MERIT_UgandaClip.tif` (GeoTIFF
  template for extent and projection)
- `../data_dir/raw/ne_10m_lakes.shp` (Natural Earth lake shapefile (plus
  .dbf, .shx, .prj))
- `../data_dir/raw/Uganda_rivers_shape.shp` (Uganda river shapefile
  (plus .dbf, .shx, .prj))

# Outputs

**Knitting never recomputes or overwrites these layers.** The computing
chunks (sections 3–6) are `eval = FALSE`; if run, each `writeRaster()`
uses `overwrite = FALSE` and stops if the file already exists. On knit,
section 2 summarizes site spacing and section 7 plots the saved layers
used in all analyses, and section 8 correlates sampling density with
habitat suitability.

- `../data_dir/processed/sample_kernel_density_20km.tif` \# 20 km
  sampling density
- `results_dir/sampling_density_vs_suitability.csv` \# section 8
- `../data_dir/processed/river_kernel_density_10km.tif` \# 10 km
  river+lake edge density  
- `../data_dir/processed/river_kernel_density_5km.tif` \# 5 km
  river+lake edge density  
- `../data_dir/processed/river_kernel_density_3km.tif` \# 3 km
  river+lake edge density
- `../data_dir/processed/river_kernel_density_2km.tif` \# 2 km
  river+lake edge density  
- `../data_dir/processed/river_kernel_density_1km.tif` \# 1 km
  river+lake edge density  
- `../data_dir/processed/lake_binary.tif` \# binary lake mask (1 =
  water, 0 = land)  
- `../data_dir/processed/geo_dist_uniform.tif` \# uniform geographic
  distance raster

# 2. Spacing of sampling sites (choice of the sampling-density bandwidth)

The 20-km sampling-density bandwidth (section 3) approximately matches
the local spacing of sampling sites. Nearest-neighbour distances among
the 67 modelled sites (50-KB excluded). Runs on knit (fast).

``` r
pairs <- read.csv("../input/Gff_11loci_68sites_cse.csv")
pairs <- pairs[pairs$Var1 != "50-KB" & pairs$Var2 != "50-KB", ]
sites <- unique(rbind(
  data.frame(site = pairs$Var1, lon = pairs$long1, lat = pairs$lat1),
  data.frame(site = pairs$Var2, lon = pairs$long2, lat = pairs$lat2)
))
nrow(sites)  # 67
```

    ## [1] 67

``` r
d_km <- drop_units(st_distance(st_as_sf(sites, coords = c("lon", "lat"), crs = 4326))) / 1000
diag(d_km) <- NA
nn_km <- apply(d_km, 1, min, na.rm = TRUE)

summary(nn_km)   # mean nearest-neighbour distance (17.6 km in the Methods)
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

# 3. Sampling Kernel Density

``` r
# Read pairwise CSE data and extract unique coordinates
pairs <- read.csv("../input/Gff_11loci_68sites_cse.csv", header = TRUE)
coords_df <- unique(rbind(
  data.frame(long = pairs$long1, lat = pairs$lat1),
  data.frame(long = pairs$long2, lat = pairs$lat2)
))

# site coordinates in metres
coords_m <- st_coordinates(st_transform(st_as_sf(coords_df, coords = c("long", "lat"), crs = crs_geo), eqd_crs))

# 20 km bandwidth (about the mean nearest-neighbour spacing of sites, 17.6 km)
sampling_kd <- kernel_density(coords_m, 20, "sampling_20km")
plot(sampling_kd, axes = FALSE, box = FALSE, frame.plot = FALSE, main = "Sampling 20 km")

# Save output
writeRaster(sampling_kd, file.path(data_dir, "processed/sample_kernel_density_20km.tif"), overwrite = FALSE)
```

# 4. River (and Lake Edge) Kernel Density

``` r
# Read lakes https://www.naturalearthdata.com/downloads/10m-physical-vectors/
lakes_ne <- st_read(file.path(data_dir,"raw/ne_10m_lakes.shp")) # After downloading and unzipping
lakes_ne <- st_transform(lakes_ne, crs = crs_geo)

# Convert terra extent to sf polygon (projected extent)
ext_poly <- as.polygons(ext_m) |> st_as_sf()
st_crs(ext_poly) <- st_crs(proj_temp)  # same CRS as proj_temp

# Transform extent polygon to crs_geo to match lakes_ne
ext_poly_geo <- st_transform(ext_poly, crs = crs_geo)

# Filter lakes that intersect the raster extent
sf_use_s2(FALSE)
target_lakes <- lakes_ne[st_intersects(lakes_ne, ext_poly_geo, sparse = FALSE), ]

# Convert lake polygons to boundaries (as lines)  
lake_edges <- st_boundary(target_lakes)

# In case of MULTILINESTRINGs, flatten them to LINESTRINGs
lake_edges <- st_cast(lake_edges, "LINESTRING")

plot(lake_edges$geometry)

# Read river shapefile and ensure WGS84 projection
rivers_only <- st_read(file.path(data_dir, "raw/Uganda_rivers_shape.shp"))
rivers_only <- st_transform(rivers_only, crs = crs_geo)

# Combine with rivers
rivers <- c(
  st_geometry(rivers_only),    # existing river lines
  st_geometry(lake_edges)      # lake perimeters as lines
)
plot(st_geometry(rivers))

# Explode all to LINESTRING first
rivers <- st_cast(rivers, "LINESTRING")

# Densify rivers using 250 meter spacing with parallel workers
options(future.rng.onMisuse = "ignore")    # suppress future RNG warnings
plan(multisession, workers = 4)            # 4 local cores, each gets a chunk
river_dense_list <- future_lapply(st_geometry(rivers), function(geom) { #densify
  st_segmentize(geom, dfMaxLength = set_units(250, "m"))
})
rivers_dense <- st_sf(geometry = st_sfc(river_dense_list, # Rebuild sf object
                                crs = st_crs(rivers)))
plan(sequential)                                          # Reset plan to default

# Cast to POINT geometries and project to equal-distance CRS
river_points <- st_cast(rivers_dense, "POINT")
river_points_eqd <- st_transform(river_points, crs = eqd_crs)
coords_river_m <- st_coordinates(river_points_eqd)

# river densities at 1, 2, 3, 5 and 10 km (3 km in the final model; others for Table S5)
for (bw in c(10, 5, 3, 2, 1)) {
  river_kd <- kernel_density(coords_river_m, bw, paste0("river_", bw, "km"))
  plot(river_kd, axes = FALSE, box = FALSE, frame.plot = FALSE, main = paste("Rivers", bw, "km"))
  writeRaster(river_kd, file.path(data_dir, paste0("processed/river_kernel_density_", bw, "km.tif")), overwrite = FALSE)
}
```

# 5. Lake binary mask (using target_lakes)

``` r
# target_lakes: sf of lake polygons already filtered to our extent
# Convert to Spatial for rasterization
target_lakes_sp <- as(target_lakes, "Spatial")

# Rasterize: 1 = lake, 0 = land
lake_binary <- rasterize(
  target_lakes_sp,
  pixels_raster,
  field      = 1,
  background = 0
)
names(lake_binary) <- "lake_binary"
plot(lake_binary, axes = FALSE, box = FALSE, frame.plot = FALSE, main = "Lakes")

# Save lake mask
writeRaster(lake_binary, file.path(data_dir, "processed/lake_binary.tif"), overwrite = FALSE)
```

# 6. Uniform geographic distance layer

``` r
# Copy the template and set every value to 1
geo_dist <- pixels_raster
values(geo_dist) <- 1
names(geo_dist) <- "geo_dist_uniform"
plot(geo_dist, axes = FALSE, box = FALSE, frame.plot = FALSE, main = "Uniform surface")

# Save uniform distance raster
writeRaster(geo_dist, file.path(data_dir, "processed/geo_dist_uniform.tif"), overwrite = FALSE)
```

# 7. Saved layers used in all analyses

``` r
proc <- file.path(data_dir, "processed")
saved <- c(
  "Sampling density, 20 km"     = "sample_kernel_density_20km.tif",
  "River + lake-edge density, 1 km"  = "river_kernel_density_1km.tif",
  "River + lake-edge density, 2 km"  = "river_kernel_density_2km.tif",
  "River + lake-edge density, 3 km (final model)" = "river_kernel_density_3km.tif",
  "River + lake-edge density, 5 km"  = "river_kernel_density_5km.tif",
  "River + lake-edge density, 10 km" = "river_kernel_density_10km.tif",
  "Lakes (1 = water)"           = "lake_binary.tif",
  "Uniform surface (path length)" = "geo_dist_uniform.tif"
)
par(mfrow = c(3, 3), mar = c(1, 1, 2.5, 4))
for (lbl in names(saved)) {
  plot(raster(file.path(proc, saved[[lbl]])), main = lbl, cex.main = 0.9,
       axes = FALSE, box = FALSE, frame.plot = FALSE)
}
par(mfrow = c(1, 1))
```

![](../figures/knitted_mds/02-plot-saved-layers-1.png)<!-- -->

# 8. Sampling density vs habitat suitability

Does sampling density simply track habitat suitability? Cell-by-cell
correlation between the 20-km sampling density and the combined
suitability layer (maximum of the two suitability models, as in `05`),
within suitable habitat only (suitability \> 0.05, the same mask used
for the connectivity and bivariate maps in `05`), and for comparison
across the whole extent. Runs on knit (fast); the table is written only
if it does not exist yet.

``` r
results_dir <- "/uufs/chpc.utah.edu/common/home/saarman-group1/uganda-tsetse-LG/results"

samp <- raster(file.path(data_dir, "processed", "sample_kernel_density_20km.tif"))

# combined habitat suitability (maximum of the two layers), as in 05
fao    <- raster(file.path(data_dir, "FAO_fuscipes_2001.tif"))
update <- raster(file.path(data_dir, "SDM_2018update.tif"))
fao_crop    <- crop(fao, update)
update_crop <- crop(update, fao_crop)
suit <- max(resample(fao_crop, update_crop), update_crop, na.rm = TRUE)
suit <- resample(crop(suit, samp), crop(samp, suit))
samp <- crop(samp, suit)

cor_pair <- function(x, y, label) {
  keep <- complete.cases(x, y)
  data.frame(area = label, n_cells = sum(keep),
             Pearson  = cor(x[keep], y[keep]),
             Spearman = cor(x[keep], y[keep], method = "spearman"))
}

s_vals <- values(samp)
h_vals <- values(suit)
suitable <- !is.na(h_vals) & h_vals > 0.05

samp_suit_cor <- rbind(
  cor_pair(s_vals[suitable], h_vals[suitable], "Suitable habitat (suitability > 0.05)"),
  cor_pair(s_vals, h_vals, "Whole extent")
)
samp_suit_cor
```

    ##                                    area n_cells     Pearson   Spearman
    ## 1 Suitable habitat (suitability > 0.05)  332154 -0.05231392 -0.1854941
    ## 2                          Whole extent  509760  0.19318295  0.3061876

``` r
f <- file.path(results_dir, "sampling_density_vs_suitability.csv")
if (!file.exists(f)) write.csv(samp_suit_cor, f, row.names = FALSE)
```
