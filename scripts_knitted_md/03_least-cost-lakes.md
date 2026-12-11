03 Least-cost paths avoiding lakes
================
Norah Saarman
2026-12-11

- [Inputs](#inputs)
- [Outputs](#outputs)
- [Setup](#setup)
- [1. Conductance surface from the lake layer (not run on
  knit)](#1-conductance-surface-from-the-lake-layer-not-run-on-knit)
- [2. Build least-cost paths for each site pair (not run on
  knit)](#2-build-least-cost-paths-for-each-site-pair-not-run-on-knit)
- [3. Map the least-cost paths](#3-map-the-least-cost-paths)

RStudio Configuration: - **R version:** R 4.4.0 (Geospatial packages) -
**Number of cores:** 4 (up to 32 available) - **Account:** saarman-np -
**Partition:** saarman-np (now auto allows multiple simultaneous jobs) -
**Memory per job:** 100G (cluster limit: 1000G total; avoid exceeding
half)

# Inputs

- `../input/Gff_11loci_68sites_cse.csv` - pairwise CSE table with site
  coordinates (long1, lat1, long2, lat2)
- `data_dir/processed/lake_binary.tif` - binary lake mask (1 = water, 0
  = land), from `02_prepare_rasters.Rmd`
- `data_dir/raw/ne_10m_lakes.shp` - Natural Earth lakes, for the map

# Outputs

- `data_dir/processed/LC_paths.shp` - least-cost path between every site
  pair (avoiding lakes), with CSE attached. Used by
  `04_extract_envvar.Rmd`.

**Knitting never recomputes or overwrites the paths.** Sections 1–2
(conductance surface and path building) are `eval = FALSE`; if run, they
stop if `LC_paths.shp` already exists. On knit, section 3 maps the saved
paths.

# Setup

``` r
library(raster)
library(gdistance)
library(sp)
library(sf)
library(ggplot2)
library(rnaturalearth)
library(future.apply)

# base directories
data_dir  <- "/uufs/chpc.utah.edu/common/home/saarman-group1/uganda-tsetse-LG/data"
input_dir <- "../input"

# pairwise CSE table with site coordinates
G.table <- read.csv(file.path(input_dir, "Gff_11loci_68sites_cse.csv"), header = TRUE)
```

# 1. Conductance surface from the lake layer (not run on knit)

gdistance uses conductance (higher = easier to cross). Land = 10 and
water = 1, so crossing a lake costs 10 times as much as crossing land:
paths go around lakes where possible but are not forbidden from crossing
them.

``` r
lakes <- raster(file.path(data_dir, "processed", "lake_binary.tif"))

conductance <- lakes
conductance[lakes == 0] <- 10   # land: easy to cross
conductance[lakes == 1] <- 1    # water: 10x harder to cross

# transition matrix (mean conductance of neighbouring cells, 16 directions)
tr <- transition(
  conductance,
  transitionFunction = function(x) mean(x),
  directions         = 16
)

# correct for cell distances on a lon/lat grid
trCorr <- geoCorrection(tr, type = "c")
```

# 2. Build least-cost paths for each site pair (not run on knit)

If run, it stops if `LC_paths.shp` already exists, so the paths used in
the paper are never overwritten.

``` r
paths_file <- file.path(data_dir, "processed", "LC_paths.shp")
if (file.exists(paths_file)) stop("Exists, not overwritten: ", paths_file)

plan(multisession, workers = 4)

paths <- future_lapply(seq_len(nrow(G.table)), function(i) {
  from <- c(G.table$long1[i], G.table$lat1[i])
  to   <- c(G.table$long2[i], G.table$lat2[i])
  sl   <- shortestPath(trCorr, from, to, output = "SpatialLines")
  sp::proj4string(sl) <- sp::CRS("+proj=longlat +datum=WGS84 +no_defs")

  metadata <- data.frame(
    Var1 = G.table$Var1[i],
    Var2 = G.table$Var2[i],
    id   = paste(G.table$Var1[i], G.table$Var2[i], sep = "_"),
    CSE  = G.table$CSEdistance[i],
    row.names = row.names(sl)
  )
  SpatialLinesDataFrame(sl, data = metadata)
})

plan(sequential)

# combine into one sf object and save
lines_sf <- st_as_sf(do.call(rbind, paths))
lines_sf <- st_set_crs(lines_sf, 4326)

st_write(lines_sf, dsn = paths_file)
```

# 3. Map the least-cost paths

Paths coloured by observed connectivity (1 − scaled CSE), with the same
colours as the connectivity maps in `05` (Figure 4).

``` r
lines_sf <- st_read(file.path(data_dir, "processed", "LC_paths.shp"), quiet = TRUE)

# exclude 50-KB, as in all analyses (see input/README.md)
lines_sf <- lines_sf[lines_sf$Var1 != "50-KB" & lines_sf$Var2 != "50-KB", ]
lines_sf$connectivity <- 1 - (lines_sf$CSE - min(lines_sf$CSE)) / (max(lines_sf$CSE) - min(lines_sf$CSE))
lines_sf <- lines_sf[order(lines_sf$connectivity), ]   # most connected pairs drawn on top

# connectivity colours used in all maps of the paper
connectivity_colors <- colorRampPalette(c("#FFFF00", "#FFA500", "#FF4500", "#700E40", "#2E003E"))(100)

# map extent from the lake raster
r_ext <- extent(raster(file.path(data_dir, "processed", "lake_binary.tif")))
xlim <- c(r_ext@xmin, r_ext@xmax)
ylim <- c(r_ext@ymin, r_ext@ymax)

# country outlines and lakes (lakes in black, as in all maps)
africa   <- st_transform(ne_countries(scale = "medium", continent = "Africa", returnclass = "sf"), 4326)
lakes_ne <- st_make_valid(st_read(file.path(data_dir, "raw", "ne_10m_lakes.shp"), quiet = TRUE))

ggplot() +
  geom_sf(data = africa, fill = "white", color = "black", linewidth = 0.25) +
  geom_sf(data = lines_sf, aes(color = connectivity), linewidth = 0.4) +
  geom_sf(data = lakes_ne, fill = "black", color = NA) +
  scale_color_gradientn(colors = connectivity_colors, name = "Connectivity") +
  coord_sf(xlim = xlim, ylim = ylim, expand = FALSE) +
  theme_void() +
  theme(
    legend.ticks = element_blank(),  # colour-bar ticks fail with theme_void() in ggplot2 4
    legend.background = element_rect(fill = alpha("white", 0.6), color = NA)
  )
```

<figure>
<img src="../figures/knitted_mds/03-plot-least-cost-paths-1.png"
alt="Least-cost paths coloured by observed connectivity" />
<figcaption aria-hidden="true">Least-cost paths coloured by observed
connectivity</figcaption>
</figure>
