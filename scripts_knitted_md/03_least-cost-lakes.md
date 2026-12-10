03 Least-cost paths avoiding lakes
================
Norah Saarman
2026-12-10

- [Inputs](#inputs)
- [Outputs](#outputs)
- [Setup](#setup)
- [1. Conductance surface from the lake
  layer](#1-conductance-surface-from-the-lake-layer)
- [2. Build least-cost paths for each site
  pair](#2-build-least-cost-paths-for-each-site-pair)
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

# Outputs

- `data_dir/processed/LC_paths.shp` - least-cost path between every site
  pair (avoiding lakes), with CSE attached. Used by
  `04_extract_envvar.Rmd`.

The path-building chunk is set to `eval = FALSE`: the shapefile already
exists, so knitting only reads it and draws the map.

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

# 1. Conductance surface from the lake layer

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

# 2. Build least-cost paths for each site pair

Not run on knit (`eval = FALSE`). Running it would replace
`LC_paths.shp`.

``` r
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

st_write(lines_sf,
         dsn = file.path(data_dir, "processed", "LC_paths.shp"),
         delete_layer = TRUE)
```

# 3. Map the least-cost paths

``` r
lines_sf <- st_read(file.path(data_dir, "processed", "LC_paths.shp"), quiet = TRUE)

# exclude 50-KB, as in all analyses (see input/README.md)
lines_sf <- lines_sf[lines_sf$Var1 != "50-KB" & lines_sf$Var2 != "50-KB", ]

# map extent from the lake raster
r_ext <- extent(lakes)
xlim <- c(r_ext@xmin, r_ext@xmax)
ylim <- c(r_ext@ymin, r_ext@ymax)

# Natural Earth background
uganda   <- st_transform(ne_countries(scale = "medium", continent = "Africa", returnclass = "sf"), 4326)
lakes_ne <- st_transform(ne_download(scale = 10, type = "lakes", category = "physical", returnclass = "sf"), 4326)
```

    ## Reading 'ne_10m_lakes.zip' from naturalearth...

``` r
lakes_ne <- st_make_valid(lakes_ne)

ggplot() +
  geom_sf(data = uganda, fill = "white", color = "black") +
  geom_sf(data = lines_sf, aes(color = CSE), size = 0.6) +
  geom_sf(data = lakes_ne, fill = "lightblue", color = NA, alpha = 0.5) +
  scale_color_viridis_c(name = "CSE", option = "magma", direction = -1) +
  coord_sf(xlim = xlim, ylim = ylim, expand = FALSE) +
  theme_void() +
  theme(
    legend.position = c(1.1, 0.5),
    legend.ticks = element_blank(),  # colour-bar ticks fail with theme_void() in ggplot2 4
    legend.background = element_rect(fill = alpha("white", 0.6), color = NA)
  )
```

<figure>
<img src="../figures/knitted_mds/03-plot-least-cost-paths-1.png"
alt="Least-cost paths colored by CSE" />
<figcaption aria-hidden="true">Least-cost paths colored by
CSE</figcaption>
</figure>
