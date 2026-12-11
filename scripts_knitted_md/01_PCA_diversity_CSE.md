01 PCA, genetic diversity, CSE and isolation by distance
================
Norah Saarman
2026-12-11

- [Importing data as genind object from
  .gen](#importing-data-as-genind-object-from-gen)
- [Map of sampling sites (Figure 1a)](#map-of-sampling-sites-figure-1a)
- [Visualize genetic variation with
  PCA](#visualize-genetic-variation-with-pca)
- [Considering K=2 by Evano method](#considering-k2-by-evano-method)
- [Choosing sites for Random Forest
  (K=2)](#choosing-sites-for-random-forest-k2)
- [Genetic diversity](#genetic-diversity)
- [Cavalli-Sforza and Edwards’ Distance
  (CSE)](#cavalli-sforza-and-edwards-distance-cse)
- [Isolation by Distance & Mantel
  tests](#isolation-by-distance--mantel-tests)
- [Mantel Correlogram](#mantel-correlogram)
- [Linearized FST (alternative genetic distance, for comparison with
  CSE)](#linearized-fst-alternative-genetic-distance-for-comparison-with-cse)
  - [Compute and save (runs on the first knit only; may take 10–30
    minutes)](#compute-and-save-runs-on-the-first-knit-only-may-take-1030-minutes)
  - [Compare CSE and linearized FST (Supplementary
    Table)](#compare-cse-and-linearized-fst-supplementary-table)

RStudio Configuration: - **R version:** R 4.4.0 (Geospatial packages)  
- **Number of cores:** 4 (up to 32 available)  
- **Account:** saarman-np  
- **Partition:** saarman-np (now auto allows multiple simultaneous
jobs)  
- **Memory per job:** 100G (cluster limit: 1000G total; avoid exceeding
half)

**Inputs**  
- `../input/Gff_11loci_allsites_genepop.gen`  
- `../input/Gff_11loci_allsites_indinfo.txt`

**Outputs**  
- **In‐memory objects**  
- `Gff.genind` (genind object with population factors)  
- `pca_result3` (PCA of all samples)  
- `pca_result` (PCA for each K2 cluster: north & south)  
- `cse_combined` (data frame of CSE distances and coordinates)  
- **Figures** (in `results/figures_pub/`, written only if missing)  
- `Fig1a_site_map.pdf` - map of sampling sites by cluster (Figure 1a)  
- `Fig1b_PCA_all_sites.pdf` - PCA of all individuals (Figure 1b)  
- `FigS2_IBD_Mantel.pdf` - Mantel tests and IBD within clusters
(Supplementary Figure S2)  
- `FigS3_Mantel_correlograms.pdf` - Mantel correlograms (Supplementary
Figure S3)  
- **CSV**  
- `../input/Gff_11loci_68sites_cse.csv` - CSE table (fixed input; the
write line is commented out)  
- `../input/Gff_FST_linearized.csv` - linearized FST (written on the
first knit only)

``` r
library(adegenet)
library(geosphere)
library(igraph)
library(ggplot2)
library(dplyr)
library(hierfstat)
library(pegas)
library(PopGenReport)
library(poppr)
library(ade4)
library(vegan)
library(sf)
library(rnaturalearth)

data_dir <- "/uufs/chpc.utah.edu/common/home/saarman-group1/uganda-tsetse-LG/data"

# reset the default ggplot theme (guards against packages that set an outdated one)
theme_set(theme_grey())

# cluster colours used in all figures of the paper
cluster_colors <- c(north = "#1f78b4", south = "#e66101", west = "#8d55ad", nw_mixed = "grey50")

# publication figures (written only if the file does not exist yet)
pub_dir <- "/uufs/chpc.utah.edu/common/home/saarman-group1/uganda-tsetse-LG/results/figures_pub"
save_pub_plot <- function(name, width, height) {   # base graphics: saves the current plot
  f <- file.path(pub_dir, name)
  if (!file.exists(f)) {
    p <- recordPlot()
    pdf(f, width = width, height = height)
    replayPlot(p)
    invisible(dev.off())
  }
}
```

# Importing data as genind object from .gen

``` r
# 1. Genepop .gen file "./input/Gff_11loci_allsites_genepop.gen" 
Gff.genind <- read.genepop("../input/Gff_11loci_allsites_genepop.gen", ncode = 3)
```

    ## 
    ##  Converting data from a Genepop .gen file to a genind object... 
    ## 
    ## 
    ## File description:  Glossina fuscipes fuscipes Uganda, all sites, 11 loci, GpCAG133 has a lot of missing data 
    ## 
    ## ...done.

``` r
# Metadata with base R function read.csv()
Gff <- read.csv("../input/Gff_11loci_allsites_indinfo.txt", header=TRUE, sep = "\t")

# Add site code to @pop slot
Gff.genind@pop <- as.factor(Gff$SiteCode)

# Check genind object
Gff.genind
```

    ## /// GENIND OBJECT /////////
    ## 
    ##  // 2,736 individuals; 11 loci; 162 alleles; size: 1.9 Mb
    ## 
    ##  // Basic content
    ##    @tab:  2736 x 162 matrix of allele counts
    ##    @loc.n.all: number of alleles per locus (range: 7-28)
    ##    @loc.fac: locus factor for the 162 columns of @tab
    ##    @all.names: list of allele names for each locus
    ##    @ploidy: ploidy of each individual  (range: 2-2)
    ##    @type:  codom
    ##    @call: read.genepop(file = "../input/Gff_11loci_allsites_genepop.gen", 
    ##     ncode = 3)
    ## 
    ##  // Optional content
    ##    @pop: population of each individual (group size range: 8-236)

``` r
summary(Gff.genind)
```

    ## 
    ## // Number of individuals: 2736
    ## // Group sizes: 19 20 25 15 10 8 20 15 20 20 9 24 25 26 25 13 17 25 20 20 17 15 13 21 25 37 20 26 15 24 25 29 15 25 16 64 40 25 20 20 18 13 32 24 24 26 40 40 40 38 55 25 30 236 33 32 40 35 33 40 16 32 40 18 62 14 46 60 59 35 40 65 15 8 28 17 119 119 15 24 24 40 35 35 24 24
    ## // Number of alleles per locus: 27 7 17 8 10 15 9 13 28 10 18
    ## // Number of alleles per group: 65 65 65 61 52 50 60 60 59 57 52 54 69 66 57 50 50 59 56 56 55 60 59 61 62 70 59 61 54 58 66 55 51 47 56 56 49 49 49 47 48 46 48 38 43 41 46 54 62 77 82 64 52 73 34 35 42 42 33 35 35 33 44 41 57 40 61 58 58 53 40 60 48 35 46 40 50 65 46 40 36 31 37 32 28 28
    ## // Percentage of missing data: 3.25 %
    ## // Observed heterozygosity: 0.72 0.44 0.51 0.2 0.59 0.51 0.33 0.43 0.71 0.51 0.65
    ## // Expected heterozygosity: 0.85 0.63 0.69 0.23 0.71 0.73 0.5 0.56 0.87 0.7 0.84

# Map of sampling sites (Figure 1a)

All 87 sites coloured by genetic cluster; newly genotyped Kenyan sites
(81, 82, 84–87) marked with an asterisk.

``` r
site_info <- Gff %>%
  distinct(SiteCode, .keep_all = TRUE) %>%
  transmute(site = SiteCode, lon = SiteLong, lat = SiteLat, cluster = SiteMajCluster,
            number = as.integer(sub("-.*", "", SiteCode)),
            new = number %in% c(81, 82, 84, 85, 86, 87))

lakes_map  <- st_make_valid(st_read(file.path(data_dir, "raw", "ne_10m_lakes.shp"), quiet = TRUE))
africa_map <- ne_countries(continent = "Africa", scale = "medium", returnclass = "sf")
map_xlim <- c(28.6, 35.4); map_ylim <- c(-1.5, 4.73)

p_sites <- ggplot() +
  geom_sf(data = africa_map, fill = "white", color = "black", linewidth = 0.25) +
  geom_sf(data = lakes_map, fill = "black", color = NA) +
  geom_point(data = site_info, aes(lon, lat, fill = cluster), shape = 21, size = 2.5, stroke = 0.3) +
  geom_text(data = site_info, aes(lon, lat, label = ifelse(new, paste0(number, "*"), number)),
            size = 1.8, nudge_y = 0.12) +
  scale_fill_manual(values = cluster_colors, name = "Cluster",
                    labels = c(north = "North", south = "South", west = "West", nw_mixed = "Admixed")) +
  coord_sf(xlim = map_xlim, ylim = map_ylim, expand = FALSE) +
  theme_void() +
  theme(panel.background = element_rect(fill = "white", color = NA))
p_sites
```

![](../figures/knitted_mds/01-site-map-1.png)<!-- -->

``` r
fig_file <- file.path(pub_dir, "Fig1a_site_map.pdf")
if (!file.exists(fig_file)) ggsave(fig_file, plot = p_sites, width = 6, height = 6, bg = "white")
```

# Visualize genetic variation with PCA

All samples:

``` r
# replace NAs with locus means for PCA
gen_tab <- tab(Gff.genind, NA.method = "mean")
pca_result3 <- dudi.pca(gen_tab, cent = FALSE, scale = TRUE, scannf = FALSE, nf = 4)
var_explained <- round(100 * pca_result3$eig / sum(pca_result3$eig), 1)

# colour individuals by their site's genetic cluster
ind_cluster <- Gff$SiteMajCluster[match(as.character(pop(Gff.genind)), Gff$SiteCode)]
par(mar = c(5, 4, 2, 1))
plot(pca_result3$li[, 1:2], col = adjustcolor(cluster_colors[ind_cluster], 0.6), pch = 19, cex = 0.7,
     xlab = paste0("PC1 (", var_explained[1], "%)"),
     ylab = paste0("PC2 (", var_explained[2], "%)"))
legend("topright", legend = c("North", "South", "West", "Admixed (41, 42)"),
       col = cluster_colors, pch = 19, bty = "n")
```

![](../figures/knitted_mds/01-pca-all-1.png)<!-- -->

``` r
save_pub_plot("Fig1b_PCA_all_sites.pdf", width = 7, height = 6)
```

# Considering K=2 by Evano method

``` r
# Add K2 cluster combining "south" and "west" into "south"
Gff$K2 <- ifelse(Gff$SiteMajCluster %in% c("south", "west"), "south", Gff$SiteMajCluster)
```

PCA within each K=2 cluster, coloured by subcluster (shows the western
subcluster within the South).

``` r
par(mfrow = c(1, 2), mar = c(5, 4, 3, 1))
for (region in c("north", "south")) {
  genind_sub <- Gff.genind[pop(Gff.genind) %in% Gff$SiteCode[Gff$K2 == region]]
  gen_tab <- tab(genind_sub, NA.method = "mean")
  pca_result <- dudi.pca(gen_tab, cent = FALSE, scale = TRUE, scannf = FALSE, nf = 4)
  var_explained <- round(100 * pca_result$eig / sum(pca_result$eig), 1)
  sub_cluster <- Gff$SiteMajCluster[match(as.character(pop(genind_sub)), Gff$SiteCode)]
  plot(pca_result$li[, 1:2], col = adjustcolor(cluster_colors[sub_cluster], 0.6), pch = 19, cex = 0.7,
       main = paste(tools::toTitleCase(region), "cluster"),
       xlab = paste0("PC1 (", var_explained[1], "%)"),
       ylab = paste0("PC2 (", var_explained[2], "%)"))
}
```

![](../figures/knitted_mds/01-pca-k2-1.png)<!-- -->

``` r
par(mfrow = c(1, 1))
```

# Choosing sites for Random Forest (K=2)

Filter out any Gff\$Cluster == nogroup to avoid admixed individuals,
which will inflate the genetic distance within each geographic region.

Filter out 50-KB because it is so geographically separate and Beadell’s
mtDNA sequence data shows it is distinct.

Filtering for only largest/most complete genetic sample from each group
of sites closer than 2 km for gps within each Gff\$SiteMajCluster
independently so that we get best samples from both north and south of
the river/Lake Kyoga dividing north and south.

``` r
# Create filtered copy of Gff excluding 'nogroup'
Gff_filt <- Gff[Gff$Cluster != "nogroup", ]

# Remove "50-KB"
Gff_filt <- Gff_filt[Gff_filt$SiteCode != "50-KB", ]

# Ensure Gff$SiteCode matches pop(Gff.genind)
Gff_filt$SiteCode <- as.character(Gff_filt$SiteCode)
pop_names <- as.character(pop(Gff.genind))

if (!all(Gff_filt$SiteCode %in% pop_names)) {
  Gff_filt <- Gff_filt[match(pop_names, Gff_filt$SiteCode), ]
  stopifnot(all(as.character(pop(Gff.genind)) == Gff_filt$SiteCode))
}

# Initialize storage
selected_sites <- character()
report_list <- list()

# Loop through each K2 cluster separately (north/south)
for (region in c("north","south")) {
  Gff_sub <- Gff_filt[Gff_filt$K2 == region, ]
  # Build coordinate matrix
  xy <- cbind(lon = Gff_sub$SiteLong, lat = Gff_sub$SiteLat)
  dist_mat <- distm(xy, fun = distHaversine)
  # Define adjacency for <2 km
  threshold_m <- 2000
  adj_mat <- dist_mat < threshold_m
  # Create undirected graph of close sites
  g <- graph_from_adjacency_matrix(adj_mat, mode = "undirected", diag = FALSE)
  clust_ids <- components(g)$membership
  # For each group of sites within 2 km, pick the SiteCode with the most individuals in Gff.genind
  for (cid in unique(clust_ids)) {
    site_group <- Gff_sub$SiteCode[clust_ids == cid]
    counts <- table(pop(Gff.genind)[pop(Gff.genind) %in% site_group])
    best_site <- names(which.max(counts))
    selected_sites <- c(selected_sites, best_site)
    report_list[[best_site]] <- site_group
  }
}

# Subset Gff and Gff.genind to selected sites
Gff_rf <- Gff_filt[Gff_filt$SiteCode %in% selected_sites, ]
Gff.genind_rf <- Gff.genind[pop(Gff.genind) %in% selected_sites]

# Report selected SiteCodes by region
# print(split(Gff_rf$SiteCode, Gff_rf$K2))

# Report groupings and selected representative from each 2-km group
report_df <- data.frame(
  selected = names(report_list),
  group = sapply(report_list, function(x) paste(sort(unique(x)), collapse = ", ")),
  row.names = NULL
)
#print(report_df)
```

Remove smaller sample size(s) of any 2-3 sites within 2 km of each
other: 04-OM, 29-KO, 13-GOR, 34-AMI, 35-DK, 39-OC, 53-UWA, 77-NB, 80-SA

Brings total site count down to 75.

``` r
Gff.genind_rf # group size 8-236
```

    ## /// GENIND OBJECT /////////
    ## 
    ##  // 2,492 individuals; 11 loci; 162 alleles; size: 1.8 Mb
    ## 
    ##  // Basic content
    ##    @tab:  2492 x 162 matrix of allele counts
    ##    @loc.n.all: number of alleles per locus (range: 7-28)
    ##    @loc.fac: locus factor for the 162 columns of @tab
    ##    @all.names: list of allele names for each locus
    ##    @ploidy: ploidy of each individual  (range: 2-2)
    ##    @type:  codom
    ##    @call: .local(x = x, i = i, j = j, drop = drop)
    ## 
    ##  // Optional content
    ##    @pop: population of each individual (group size range: 8-236)

``` r
table(pop(Gff.genind_rf))
```

    ## 
    ## 01-AIN 02-GAN 03-DUK 05-BLA 06-LEA 07-OSG  08-MY 09-ORB 10-PAG 11-OYA 12-OLO 
    ##     19     20     25     10      8     20     15     20     20      9     24 
    ## 14-OKS 15-NGO 16-PAW 17-LAG 18-BOL 19-KTC 20-TUM  21-KT 22-OMI  23-PD 24-KIL 
    ##     26     25     13     17     25     20     20     17     15     13     21 
    ## 25-CHU  26-OG 27-OCA 28-AKA 30-OLE 31-ACA 32-APU  33-AP 36-UGT  37-OT 38-OCU 
    ##     25     37     20     26     24     25     29     15     64     40     25 
    ## 40-KAG  43-OS  44-MK 45-BKD  46-PT  47-BK  48-BN  51-MF  52-KR  54-MS 55-KAF 
    ##     20     32     24     24     26     40     40     38     55     30    236 
    ##  56-MA  57-KG  58-SS  59-EB  60-NA  61-KO  62-NS  63-DB  64-KL  65-BZ  66-BY 
    ##     33     32     40     35     33     40     16     32     40     18     62 
    ## 67-WAM  68-LI  69-BV 70-MGG  71-BD  72-JN 73-IGG 74-NAM 75-KIS  76-TB  78-OK 
    ##     14     46     60     59     35     40     65     15      8     28    119 
    ##  79-BU 81-BUD 82-BON  83-ND 84-MAN 85-KSS 86-SUB 87-KAR 
    ##    119     24     24     40     35     35     24     24

Too imbalanced… - Downsample 55-KAF, 78-OK, 79-BU to N individuals
(e.g., 50) - Remove sites with fewer than n=15

``` r
# Set thresholds
min_n <- 15
max_n <- 50

# Compute sample sizes per population
pop_sizes <- table(pop(Gff.genind_rf))

# Keep populations with n >= min_n
pops_to_keep <- names(pop_sizes[pop_sizes >= min_n])

# Indices to retain (random downsampling to max_n; seeded so a recomputation is repeatable)
set.seed(2026)
inds_keep <- unlist(lapply(pops_to_keep, function(p) {
  inds <- which(pop(Gff.genind_rf) == p)
  if (length(inds) > max_n) {
    sample(inds, max_n)  # downsample
  } else {
    inds  # keep as-is
  }
}))

#Subset both genind and metadata
Gff.genind_rf <- Gff.genind_rf[inds_keep]
Gff_rf <- Gff_rf[inds_keep, ]

# Re-check population sizes
Gff.genind_rf
```

    ## /// GENIND OBJECT /////////
    ## 
    ##  // 2,028 individuals; 11 loci; 162 alleles; size: 1.4 Mb
    ## 
    ##  // Basic content
    ##    @tab:  2028 x 162 matrix of allele counts
    ##    @loc.n.all: number of alleles per locus (range: 7-28)
    ##    @loc.fac: locus factor for the 162 columns of @tab
    ##    @all.names: list of allele names for each locus
    ##    @ploidy: ploidy of each individual  (range: 2-2)
    ##    @type:  codom
    ##    @call: .local(x = x, i = i, j = j, drop = drop)
    ## 
    ##  // Optional content
    ##    @pop: population of each individual (group size range: 15-50)

``` r
summary(Gff.genind_rf)
```

    ## 
    ## // Number of individuals: 2028
    ## // Group sizes: 19 20 25 20 15 20 20 24 26 25 17 25 20 20 17 15 21 25 37 20 26 24 25 29 15 50 40 25 20 32 24 24 26 40 40 38 50 30 50 33 32 40 35 33 40 16 32 40 18 50 46 50 50 35 40 50 15 28 50 50 24 24 40 35 35 24 24
    ## // Number of alleles per locus: 27 7 16 8 10 12 9 12 28 9 17
    ## // Number of alleles per group: 65 65 65 60 60 59 57 54 66 57 50 59 56 56 55 60 61 62 70 59 61 58 66 55 51 54 49 49 47 48 38 43 41 46 54 77 81 52 49 34 35 42 42 33 35 35 33 44 41 55 61 56 56 53 40 57 48 46 48 55 40 36 31 37 32 28 28
    ## // Percentage of missing data: 2.51 %
    ## // Observed heterozygosity: 0.71 0.46 0.49 0.19 0.59 0.52 0.32 0.39 0.71 0.51 0.64
    ## // Expected heterozygosity: 0.84 0.63 0.68 0.23 0.71 0.72 0.5 0.54 0.87 0.7 0.84

``` r
table(pop(Gff.genind_rf))
```

    ## 
    ## 01-AIN 02-GAN 03-DUK 07-OSG  08-MY 09-ORB 10-PAG 12-OLO 14-OKS 15-NGO 17-LAG 
    ##     19     20     25     20     15     20     20     24     26     25     17 
    ## 18-BOL 19-KTC 20-TUM  21-KT 22-OMI 24-KIL 25-CHU  26-OG 27-OCA 28-AKA 30-OLE 
    ##     25     20     20     17     15     21     25     37     20     26     24 
    ## 31-ACA 32-APU  33-AP 36-UGT  37-OT 38-OCU 40-KAG  43-OS  44-MK 45-BKD  46-PT 
    ##     25     29     15     50     40     25     20     32     24     24     26 
    ##  47-BK  48-BN  51-MF  52-KR  54-MS 55-KAF  56-MA  57-KG  58-SS  59-EB  60-NA 
    ##     40     40     38     50     30     50     33     32     40     35     33 
    ##  61-KO  62-NS  63-DB  64-KL  65-BZ  66-BY  68-LI  69-BV 70-MGG  71-BD  72-JN 
    ##     40     16     32     40     18     50     46     50     50     35     40 
    ## 73-IGG 74-NAM  76-TB  78-OK  79-BU 81-BUD 82-BON  83-ND 84-MAN 85-KSS 86-SUB 
    ##     50     15     28     50     50     24     24     40     35     35     24 
    ## 87-KAR 
    ##     24

``` r
length(unique(Gff_rf$SiteCode))
```

    ## [1] 74

Now 68 pops with group size ranges from 15-50.

# Genetic diversity

Site-level diversity statistics (Table 1, Supplementary Table S3) are
computed once and saved to `../data/site_diversity_stats.csv`; later
knits read that file (the rarefaction takes 10–20 minutes and involves
random subsampling). The three computing chunks below run only if the
file does not exist yet.

``` r
div_file <- "../data/site_diversity_stats.csv"
compute_diversity <- !file.exists(div_file)
```

Estimate allelic richness (standardized/rarefied) with pegas

``` r
genind_hf <- genind2hierfstat(Gff.genind_rf)

# This function rarefies allelic richness to the smallest sample size
allelic_richness <- allelic.richness(genind_hf)

# Extract mean rarefied allelic richness per population
mean_ar <- colMeans(allelic_richness$Ar, na.rm = TRUE)
mean_ar
```

Most diversity stats use poppr

``` r
# Compute per-population stats
div_stats <- poppr(Gff.genind_rf)

# View a summary table
div_stats
```

Hierfstat, separating by pop and rarefying to min samples size with 100
replications with own code:

``` r
set.seed(2026)
# Set rarefaction parameters
# Minimum number of individuals per population to include
min_n <- 15

# Number of random resampling repetitions per population
n_reps <- 100

# Split the genind object by population
# seppop() returns a list of genind objects, one for each population
pop_list <- seppop(Gff.genind_rf)

# For each pop, repeat random sampling n_reps times
# For each replicate:
# - Randomly sample min_n individuals (with no replacement)
# - Convert to hierfstat format
# - Run basic.stats()
# - Extract and average FIS, Ho (observed heterozygosity), and He (expected heterozygosity)
results <- lapply(names(pop_list), function(pname) {
  g <- pop_list[[pname]]
  # Skip populations with fewer than min_n individuals
  if (nInd(g) < min_n) return(NULL)
  # Repeat rarefied sampling n_reps times
  replicate(n_reps, {
    # Randomly sample min_n individuals
    inds <- sample(1:nInd(g), min_n)
    g_sub <- g[inds, ]
    # Convert to hierfstat format and compute basic stats
    hf <- genind2hierfstat(g_sub)
    bs <- basic.stats(hf)
    # Return vector of average values across loci
    c(
      FIS = mean(bs$Fis, na.rm = TRUE),
      Ho  = mean(bs$Ho, na.rm = TRUE),
      He  = mean(bs$Hs, na.rm = TRUE)
    )
  }) |>
    t() |>                  # transpose so each row = one replicate
    as.data.frame()         # convert to data frame for easy averaging
})

# Average results across replicates for each population
# Keep only populations where stats were successfully computed
names(results) <- names(pop_list)[sapply(results, is.data.frame)]

# Compute mean FIS, Ho, He across replicates
summary_stats <- do.call(rbind, lapply(results, function(df) {
  colMeans(df, na.rm = TRUE)
}))

# Format as a final summary table
summary_df <- data.frame(
  Population = rownames(summary_stats),
  round(summary_stats, 3),  # round to 3 decimal places
  row.names = NULL
)
```

Compile results from the three code chunks into one data frame

``` r
# Convert allelic richness (mean_ar) to a data frame
ar_df <- data.frame(
  Population = names(mean_ar),
  Allelic_Richness = as.numeric(mean_ar),
  row.names = NULL
)

# Convert poppr results (div_stats) to a data frame
#    (assumes div_stats has rownames corresponding to populations)
div_stats_df <- data.frame(
  Population = div_stats$Pop,
  div_stats[ , setdiff(names(div_stats), "Pop") ],
  row.names = NULL
)

# Merge all three data frames by "Population"
#    Use Reduce() for a sequential full join
summary_df <- Reduce(function(x, y) {
  merge(x, y, by = "Population", all = TRUE)
}, list(ar_df, div_stats_df, summary_df))

write.csv(summary_df, div_file, row.names = FALSE)
```

``` r
summary_df <- read.csv(div_file)
summary_df
```

    ##    Population Allelic_Richness  N MLG eMLG       SE        H    lambda
    ## 1      01-AIN         4.583157 19  19   15 1.33e-07 2.944439 0.9473684
    ## 2      02-GAN         4.260748 20  20   15 1.50e-07 2.995732 0.9500000
    ## 3      03-DUK         4.324919 25  25   15 4.18e-07 3.218876 0.9600000
    ## 4      07-OSG         4.298275 20  20   15 1.50e-07 2.995732 0.9500000
    ## 5       08-MY         4.085127 15  15   15 0.00e+00 2.708050 0.9333333
    ## 6      09-ORB         4.124468 20  20   15 1.50e-07 2.995732 0.9500000
    ## 7      10-PAG         3.989337 20  20   15 1.50e-07 2.995732 0.9500000
    ## 8      12-OLO         3.799450 24  24   15 4.63e-07 3.178054 0.9583333
    ## 9      14-OKS         4.158996 26  26   15 2.46e-07 3.258097 0.9615385
    ## 10     15-NGO         4.035677 25  25   15 4.18e-07 3.218876 0.9600000
    ## 11     17-LAG         3.671817 17  17   15 0.00e+00 2.833213 0.9411765
    ## 12     18-BOL         3.970963 25  25   15 4.18e-07 3.218876 0.9600000
    ## 13     19-KTC         4.001584 20  20   15 1.50e-07 2.995732 0.9500000
    ## 14     20-TUM         3.920779 20  20   15 1.50e-07 2.995732 0.9500000
    ## 15      21-KT         3.954186 17  17   15 0.00e+00 2.833213 0.9411765
    ## 16     22-OMI         4.306697 15  15   15 0.00e+00 2.708050 0.9333333
    ## 17     24-KIL         4.053850 21  21   15 0.00e+00 3.044522 0.9523810
    ## 18     25-CHU         3.882766 25  25   15 4.18e-07 3.218876 0.9600000
    ## 19      26-OG         4.005494 37  37   15 9.13e-07 3.610918 0.9729730
    ## 20     27-OCA         4.195913 20  20   15 1.50e-07 2.995732 0.9500000
    ## 21     28-AKA         3.955369 26  26   15 2.46e-07 3.258097 0.9615385
    ## 22     30-OLE         3.790632 24  24   15 4.63e-07 3.178054 0.9583333
    ## 23     31-ACA         4.011672 25  25   15 4.18e-07 3.218876 0.9600000
    ## 24     32-APU         3.736532 29  29   15 9.38e-07 3.367296 0.9655172
    ## 25      33-AP         3.819058 15  15   15 0.00e+00 2.708050 0.9333333
    ## 26     36-UGT         3.615759 50  50   15 0.00e+00 3.912023 0.9800000
    ## 27      37-OT         3.491427 40  40   15 1.80e-06 3.688879 0.9750000
    ## 28     38-OCU         3.415275 25  25   15 4.18e-07 3.218876 0.9600000
    ## 29     40-KAG         3.498529 20  20   15 1.50e-07 2.995732 0.9500000
    ## 30      43-OS         3.352508 32  32   15 0.00e+00 3.465736 0.9687500
    ## 31      44-MK         2.731920 24  24   15 4.63e-07 3.178054 0.9583333
    ## 32     45-BKD         2.899221 24  24   15 4.63e-07 3.178054 0.9583333
    ## 33      46-PT         2.999925 26  26   15 2.46e-07 3.258097 0.9615385
    ## 34      47-BK         3.098557 40  40   15 1.80e-06 3.688879 0.9750000
    ## 35      48-BN         3.452087 40  40   15 1.80e-06 3.688879 0.9750000
    ## 36      51-MF         4.047632 38  38   15 0.00e+00 3.637586 0.9736842
    ## 37      52-KR         4.130584 50  50   15 0.00e+00 3.912023 0.9800000
    ## 38      54-MS         3.607622 30  30   15 6.09e-07 3.401197 0.9666667
    ## 39     55-KAF         3.158181 50  50   15 0.00e+00 3.912023 0.9800000
    ## 40      56-MA         2.297347 33  33   15 0.00e+00 3.496508 0.9696970
    ## 41      57-KG         2.260882 32  32   15 0.00e+00 3.465736 0.9687500
    ## 42      58-SS         2.463630 40  40   15 1.80e-06 3.688879 0.9750000
    ## 43      59-EB         2.910498 35  35   15 9.66e-07 3.555348 0.9714286
    ## 44      60-NA         2.463815 33  33   15 0.00e+00 3.496508 0.9696970
    ## 45      61-KO         2.444742 40  40   15 1.80e-06 3.688879 0.9750000
    ## 46      62-NS         2.715141 16  16   15 0.00e+00 2.772589 0.9375000
    ## 47      63-DB         2.465209 32  32   15 0.00e+00 3.465736 0.9687500
    ## 48      64-KL         2.742293 40  40   15 1.80e-06 3.688879 0.9750000
    ## 49      65-BZ         2.972306 18  18   15 1.05e-07 2.890372 0.9444444
    ## 50      66-BY         3.202754 50  50   15 0.00e+00 3.912023 0.9800000
    ## 51      68-LI         3.409572 46  46   15 0.00e+00 3.828641 0.9782609
    ## 52      69-BV         3.228719 50  50   15 0.00e+00 3.912023 0.9800000
    ## 53     70-MGG         3.301905 50  50   15 0.00e+00 3.912023 0.9800000
    ## 54      71-BD         3.203263 35  35   15 9.66e-07 3.555348 0.9714286
    ## 55      72-JN         2.776018 40  40   15 1.80e-06 3.688879 0.9750000
    ## 56     73-IGG         3.238009 50  50   15 0.00e+00 3.912023 0.9800000
    ## 57     74-NAM         3.443531 15  15   15 0.00e+00 2.708050 0.9333333
    ## 58      76-TB         3.045357 28  28   15 0.00e+00 3.332205 0.9642857
    ## 59      78-OK         3.088576 50  50   15 0.00e+00 3.912023 0.9800000
    ## 60      79-BU         3.127337 50  50   15 0.00e+00 3.912023 0.9800000
    ## 61     81-BUD         3.124326 24  24   15 4.63e-07 3.178054 0.9583333
    ## 62     82-BON         3.088781 24  24   15 4.63e-07 3.178054 0.9583333
    ## 63      83-ND         2.251466 40  40   15 1.80e-06 3.688879 0.9750000
    ## 64     84-MAN         2.628454 35  35   15 9.66e-07 3.555348 0.9714286
    ## 65     85-KSS         2.433326 35  35   15 9.66e-07 3.555348 0.9714286
    ## 66     86-SUB         2.108145 24  24   15 4.63e-07 3.178054 0.9583333
    ## 67     87-KAR         2.310008 24  23   15 4.85e-01 3.120292 0.9548611
    ##         Hexp           Ia         rbarD    FIS    Ho    He
    ## 1  0.7208808  0.041616591  0.0042002802  0.041 0.691 0.721
    ## 2  0.6948870 -0.029117292 -0.0029556143  0.189 0.570 0.698
    ## 3  0.6866765  0.018290805  0.0018470585  0.155 0.575 0.688
    ## 4  0.6853279 -0.284413207 -0.0285812567  0.137 0.585 0.689
    ## 5  0.6384535  0.006791379  0.0006995413  0.082 0.576 0.641
    ## 6  0.6458834 -0.062158096 -0.0063755282  0.195 0.532 0.649
    ## 7  0.6489510  0.002766823  0.0002824040  0.160 0.550 0.651
    ## 8  0.6077979  0.012742568  0.0012822709  0.036 0.587 0.608
    ## 9  0.6217202 -0.087681707 -0.0088864910  0.074 0.562 0.620
    ## 10 0.6452916 -0.065758420 -0.0066475919  0.044 0.620 0.645
    ## 11 0.5699336  0.658758970  0.0679723412  0.138 0.488 0.569
    ## 12 0.6142299  0.061851960  0.0062484109  0.046 0.582 0.614
    ## 13 0.6344010  0.170825520  0.0172873245  0.072 0.575 0.636
    ## 14 0.6033110  0.122202089  0.0123856772  0.043 0.564 0.606
    ## 15 0.6328068  0.075291161  0.0077435310  0.126 0.557 0.637
    ## 16 0.6319086  0.314726418  0.0320724946  0.155 0.560 0.635
    ## 17 0.6418541  0.092842924  0.0093691731  0.048 0.604 0.641
    ## 18 0.5991458  0.095967779  0.0097815036  0.003 0.593 0.601
    ## 19 0.6206347 -0.110778501 -0.0111377650  0.016 0.623 0.622
    ## 20 0.6660260 -0.088671148 -0.0090910872  0.014 0.641 0.667
    ## 21 0.6180584  0.065423613  0.0066307659 -0.011 0.621 0.617
    ## 22 0.5974624  0.110023484  0.0112558835  0.027 0.577 0.597
    ## 23 0.6062798  0.204039654  0.0207819184  0.044 0.569 0.607
    ## 24 0.6007143 -0.063913591 -0.0064798638  0.068 0.556 0.603
    ## 25 0.6058752  0.344038061  0.0352989160  0.085 0.556 0.608
    ## 26 0.5845777  0.088533996  0.0090617988  0.082 0.536 0.584
    ## 27 0.5707955  0.064618140  0.0065406477  0.050 0.538 0.570
    ## 28 0.5679406 -0.056782035 -0.0058040628 -0.003 0.555 0.569
    ## 29 0.5702670  0.294709961  0.0298300587  0.204 0.479 0.574
    ## 30 0.5400839  0.013204821  0.0013463203  0.066 0.514 0.547
    ## 31 0.4307979 -0.102279586 -0.0107682308 -0.064 0.459 0.432
    ## 32 0.4514068 -0.067275704 -0.0077192455  0.068 0.417 0.453
    ## 33 0.5114544 -0.018314825 -0.0019553909  0.068 0.484 0.514
    ## 34 0.5043689  0.110779966  0.0113004959  0.087 0.458 0.503
    ## 35 0.5778481  0.287803253  0.0320317006  0.084 0.524 0.578
    ## 36 0.6357320 -0.015579471 -0.0015622365  0.017 0.626 0.635
    ## 37 0.6545189 -0.007927994 -0.0008004312  0.100 0.591 0.657
    ## 38 0.5809571  0.141824546  0.0143805742  0.053 0.559 0.583
    ## 39 0.4967772  0.033145778  0.0035901824  0.076 0.465 0.497
    ## 40 0.3043507  0.240653955  0.0282741339 -0.095 0.338 0.304
    ## 41 0.3154762 -0.004454101 -0.0005129762  0.012 0.310 0.316
    ## 42 0.3409243  0.040438533  0.0047139646  0.035 0.324 0.343
    ## 43 0.4873703  0.428520444  0.0487853405  0.032 0.466 0.488
    ## 44 0.4669210  0.139357083  0.0159667239 -0.104 0.509 0.467
    ## 45 0.3827947 -0.073278338 -0.0087109335  0.012 0.377 0.383
    ## 46 0.4065526  0.168554828  0.0243624995  0.103 0.387 0.408
    ## 47 0.4241162 -0.047432175 -0.0055144322 -0.029 0.439 0.423
    ## 48 0.4789701  0.052661988  0.0059018944  0.008 0.487 0.478
    ## 49 0.4859334  0.063996759  0.0072245000  0.070 0.457 0.486
    ## 50 0.5089285  0.090590732  0.0095454847  0.019 0.493 0.508
    ## 51 0.5244826 -0.002258499 -0.0002305685 -0.012 0.534 0.524
    ## 52 0.5339183 -0.027672346 -0.0028892877  0.063 0.502 0.533
    ## 53 0.5193046 -0.053979384 -0.0060350933 -0.006 0.519 0.519
    ## 54 0.5112005 -0.110396274 -0.0124005298  0.015 0.507 0.510
    ## 55 0.4444438  0.069428837  0.0074180714  0.022 0.435 0.445
    ## 56 0.5277465  0.042767647  0.0047670215  0.077 0.490 0.529
    ## 57 0.5446010 -0.173733618 -0.0195023913 -0.026 0.559 0.544
    ## 58 0.5119924 -0.001908985 -0.0002147069  0.025 0.496 0.512
    ## 59 0.5141629 -0.090534755 -0.0104298411  0.014 0.505 0.512
    ## 60 0.5019481  0.117483054  0.0123526285  0.094 0.460 0.504
    ## 61 0.5110280  0.063755017  0.0080899078  0.070 0.485 0.513
    ## 62 0.5366809  0.349669262  0.0439954174 -0.080 0.577 0.535
    ## 63 0.3537687  0.204194236  0.0258259005  0.007 0.355 0.355
    ## 64 0.3963515  0.071133644  0.0092574112 -0.007 0.403 0.395
    ## 65 0.3622693 -0.052692176 -0.0069824976  0.047 0.345 0.364
    ## 66 0.2894485  0.046481546  0.0071543028  0.027 0.285 0.292
    ## 67 0.3752051  0.033730644  0.0045145283  0.297 0.262 0.381

# Cavalli-Sforza and Edwards’ Distance (CSE)

Pairwise for all sites

``` r
# Subset genind and metadata for all sites
meta_sub <- Gff_rf[Gff_rf$K2 %in% c("north", "south"), ]
gen_sub <- Gff.genind_rf[pop(Gff.genind_rf) %in% meta_sub$SiteCode]

# Convert to genpop (aggregates by population)
genpop_sub <- genind2genpop(gen_sub)
```

    ## 
    ##  Converting data from a genind to a genpop object... 
    ## 
    ## ...done.

``` r
# Compute Cavalli-Sforza and Edwards’ distance
cse_dist <- dist.genpop(genpop_sub, method = 2)  # method = 2 (CSE distance

# Display as a matrix
cse_all <- as.matrix(cse_dist)
```

Pairwise within cluster “north”

``` r
# Subset genind and metadata
meta_sub <- Gff_rf[Gff_rf$K2 == "north", ]
gen_sub <- Gff.genind_rf[pop(Gff.genind_rf) %in% meta_sub$SiteCode]

# Convert to genpop (aggregates by population)
genpop_sub <- genind2genpop(gen_sub)
```

    ## 
    ##  Converting data from a genind to a genpop object... 
    ## 
    ## ...done.

``` r
# Compute Cavalli-Sforza and Edwards’ distance
cse_dist <- dist.genpop(genpop_sub, method = 2)  # method = 2 (CSE distance

# Display as a matrix
cse_north <- as.matrix(cse_dist)
```

Pairwise within cluster “south”

``` r
# Subset genind and metadata
meta_sub <- Gff_rf[Gff_rf$K2 == "south", ]
gen_sub <- Gff.genind_rf[pop(Gff.genind_rf) %in% meta_sub$SiteCode]

# Convert to genpop (aggregates by population)
genpop_sub <- genind2genpop(gen_sub)
```

    ## 
    ##  Converting data from a genind to a genpop object... 
    ## 
    ## ...done.

``` r
# Compute Cavalli-Sforza and Edwards’ distance
cse_dist <- dist.genpop(genpop_sub, method = 2)  # method = 2 (CSE distance)

# Display as a matrix
cse_south <- as.matrix(cse_dist)
```

Combine CSE output into a single dataframe for downstream analysis:

``` r
# Create a metadata data frame for coordinates and cluster
meta_coords <- unique(Gff_rf[, c("SiteCode", "SiteLat", "SiteLong", "K2")])
names(meta_coords) <- c("SiteCode", "lat", "long", "cluster")

# Process the "all" CSE matrix
all_df <- as.data.frame(as.table(cse_all), stringsAsFactors = FALSE)
names(all_df) <- c("Var1", "Var2", "CSEdistance")

# Keep only one triangle (Var1 < Var2 alphabetically)
all_df <- subset(all_df, Var1 < Var2)

# Merge to get lat1, long1, and Pop1_cluster
all_df <- merge(
  all_df,
  meta_coords,
  by.x = "Var1",
  by.y = "SiteCode",
  all.x = TRUE,
  suffixes = c("", ".ignore")
)
names(all_df)[names(all_df) == "lat"]       <- "lat1"
names(all_df)[names(all_df) == "long"]      <- "long1"
names(all_df)[names(all_df) == "cluster"]   <- "Pop1_cluster"

# Merge to get lat2, long2, and Pop2_cluster
all_df <- merge(
  all_df,
  meta_coords,
  by.x = "Var2",
  by.y = "SiteCode",
  all.x = TRUE,
  suffixes = c("", ".ignore")
)
names(all_df)[names(all_df) == "lat"]       <- "lat2"
names(all_df)[names(all_df) == "long"]      <- "long2"
names(all_df)[names(all_df) == "cluster"]   <- "Pop2_cluster"
# Select and order columns
all_df <- all_df[, c(
  "Var1", "Var2", "CSEdistance",
  "lat1", "long1", "lat2", "long2",
  "Pop1_cluster", "Pop2_cluster"
)]

cse_all <- all_df

# Process the "north" CSE matrix
north_df <- as.data.frame(as.table(cse_north), stringsAsFactors = FALSE)
names(north_df) <- c("Var1", "Var2", "CSEdistance")

# Keep only one triangle (Var1 < Var2 alphabetically)
north_df <- subset(north_df, Var1 < Var2)

# Merge to get lat1, long1, and Pop1_cluster
north_df <- merge(
  north_df,
  meta_coords,
  by.x = "Var1",
  by.y = "SiteCode",
  all.x = TRUE,
  suffixes = c("", ".ignore")
)
names(north_df)[names(north_df) == "lat"]       <- "lat1"
names(north_df)[names(north_df) == "long"]      <- "long1"
names(north_df)[names(north_df) == "cluster"]   <- "Pop1_cluster"

# Merge to get lat2, long2, and Pop2_cluster
north_df <- merge(
  north_df,
  meta_coords,
  by.x = "Var2",
  by.y = "SiteCode",
  all.x = TRUE,
  suffixes = c("", ".ignore")
)
names(north_df)[names(north_df) == "lat"]       <- "lat2"
names(north_df)[names(north_df) == "long"]      <- "long2"
names(north_df)[names(north_df) == "cluster"]   <- "Pop2_cluster"
# Select and order columns
north_df <- north_df[, c(
  "Var1", "Var2", "CSEdistance",
  "lat1", "long1", "lat2", "long2",
  "Pop1_cluster", "Pop2_cluster"
)]

cse_north <- north_df

# Process the "south" CSE matrix (analogous steps)
south_df <- as.data.frame(as.table(cse_south), stringsAsFactors = FALSE)
names(south_df) <- c("Var1", "Var2", "CSEdistance")
south_df <- subset(south_df, Var1 < Var2)
south_df <- merge(
  south_df,
  meta_coords,
  by.x = "Var1",
  by.y = "SiteCode",
  all.x = TRUE,
  suffixes = c("", ".ignore")
)
names(south_df)[names(south_df) == "lat"]       <- "lat1"
names(south_df)[names(south_df) == "long"]      <- "long1"
names(south_df)[names(south_df) == "cluster"]   <- "Pop1_cluster"
south_df <- merge(
  south_df,
  meta_coords,
  by.x = "Var2",
  by.y = "SiteCode",
  all.x = TRUE,
  suffixes = c("", ".ignore")
)
names(south_df)[names(south_df) == "lat"]       <- "lat2"
names(south_df)[names(south_df) == "long"]      <- "long2"
names(south_df)[names(south_df) == "cluster"]   <- "Pop2_cluster"
south_df <- south_df[, c(
  "Var1", "Var2", "CSEdistance",
  "lat1", "long1", "lat2", "long2",
  "Pop1_cluster", "Pop2_cluster"
)]

cse_south <- south_df

# Combine "north" and "south" results
cse_combined <- rbind(north_df, south_df)

# Save to CSV
# DO NOT write to ../input/Gff_11loci_68sites_cse.csv or _67sites_cse.csv:
# those are inputs to later scripts. To save a new version, uncomment and
# give it a new name; it will refuse to overwrite an existing file.
# out_cse <- "../input/Gff_11loci_67sites_cse_NEWNAME.csv"
# if (file.exists(out_cse)) stop("Exists, not overwritten: ", out_cse)
# write.csv(cse_combined, out_cse, row.names = FALSE)

# View the first few rows
head(cse_combined)
```

    ##     Var1   Var2 CSEdistance   lat1   long1   lat2   long2 Pop1_cluster
    ## 1 01-AIN 02-GAN   0.2424627 3.3044 31.1191 3.2521 31.1231        north
    ## 2 01-AIN 03-DUK   0.3169412 3.3044 31.1191 3.2671 31.1352        north
    ## 3 02-GAN 03-DUK   0.3076377 3.2521 31.1231 3.2671 31.1352        north
    ## 4 03-DUK 07-OSG   0.4064882 3.2671 31.1352 3.2110 31.7253        north
    ## 5 02-GAN 07-OSG   0.3732382 3.2521 31.1231 3.2110 31.7253        north
    ## 6 01-AIN 07-OSG   0.3726589 3.3044 31.1191 3.2110 31.7253        north
    ##   Pop2_cluster
    ## 1        north
    ## 2        north
    ## 3        north
    ## 4        north
    ## 5        north
    ## 6        north

# Isolation by Distance & Mantel tests

Uses the fixed CSE table that all models use
(`../input/Gff_11loci_68sites_cse.csv`, 50-KB excluded), so these
results match the modelled data on every knit.

``` r
set.seed(2026)  # Mantel permutations

cse_combined <- read.csv("../input/Gff_11loci_68sites_cse.csv") %>%
  filter(Var1 != "50-KB", Var2 != "50-KB") %>%
  mutate(geo_km = distHaversine(cbind(long1, lat1), cbind(long2, lat2)) / 1000)
cse_north <- filter(cse_combined, Pop1_cluster == "north", Pop2_cluster == "north")
cse_south <- filter(cse_combined, Pop1_cluster == "south", Pop2_cluster == "south")

# Optional safety checks
stopifnot(nrow(cse_north) > 0)
stopifnot(nrow(cse_south) > 0)

# Northern cluster
north_df <- filter(cse_combined, Pop1_cluster == "north", Pop2_cluster == "north")
stopifnot(nrow(north_df) > 0)

pops_n    <- sort(unique(c(north_df$Var1, north_df$Var2)))
mat_gen_n <- matrix(0, length(pops_n), length(pops_n), dimnames = list(pops_n, pops_n))
mat_geo_n <- mat_gen_n

for (i in seq_len(nrow(north_df))) {
  v1 <- north_df$Var1[i]
  v2 <- north_df$Var2[i]
  mat_gen_n[v1, v2] <- north_df$CSEdistance[i]
  mat_gen_n[v2, v1] <- north_df$CSEdistance[i]
  mat_geo_n[v1, v2] <- north_df$geo_km[i]
  mat_geo_n[v2, v1] <- north_df$geo_km[i]
}

diag(mat_gen_n) <- 0
diag(mat_geo_n) <- 0

gen_dist_n <- as.dist(mat_gen_n)
geo_dist_n <- as.dist(mat_geo_n)
mt_n <- mantel.rtest(gen_dist_n, geo_dist_n, nrepet = 999)
mt_n
```

    ## Monte-Carlo test
    ## Call: mantelnoneuclid(m1 = m1, m2 = m2, nrepet = nrepet)
    ## 
    ## Observation: 0.8016804 
    ## 
    ## Based on 999 replicates
    ## Simulated p-value: 0.001 
    ## Alternative hypothesis: greater 
    ## 
    ##      Std.Obs  Expectation     Variance 
    ## 1.147394e+01 8.878448e-04 4.870963e-03

``` r
# Southern cluster
south_df <- filter(cse_combined, Pop1_cluster == "south", Pop2_cluster == "south")
stopifnot(nrow(south_df) > 0)

pops_s    <- sort(unique(c(south_df$Var1, south_df$Var2)))
mat_gen_s <- matrix(0, length(pops_s), length(pops_s), dimnames = list(pops_s, pops_s))
mat_geo_s <- mat_gen_s

for (i in seq_len(nrow(south_df))) {
  v1 <- south_df$Var1[i]
  v2 <- south_df$Var2[i]
  mat_gen_s[v1, v2] <- south_df$CSEdistance[i]
  mat_gen_s[v2, v1] <- south_df$CSEdistance[i]
  mat_geo_s[v1, v2] <- south_df$geo_km[i]
  mat_geo_s[v2, v1] <- south_df$geo_km[i]
}

diag(mat_gen_s) <- 0
diag(mat_geo_s) <- 0

gen_dist_s <- as.dist(mat_gen_s)
geo_dist_s <- as.dist(mat_geo_s)
mt_s <- mantel.rtest(gen_dist_s, geo_dist_s, nrepet = 999)
mt_s
```

    ## Monte-Carlo test
    ## Call: mantelnoneuclid(m1 = m1, m2 = m2, nrepet = nrepet)
    ## 
    ## Observation: 0.7559635 
    ## 
    ## Based on 999 replicates
    ## Simulated p-value: 0.001 
    ## Alternative hypothesis: greater 
    ## 
    ##     Std.Obs Expectation    Variance 
    ## 7.670773202 0.001913862 0.009663215

``` r
# panel labels
label_A <- "A. Northern Mantel test"
label_B <- sprintf("B. Northern correlation (r = %.2f)", mt_n$obs)
label_C <- "C. Southern Mantel test"
label_D <- sprintf("D. Southern correlation (r = %.2f)", mt_s$obs)

par(
  mfrow = c(2, 2),
  mar   = c(4, 4, 2, 1),
  mgp   = c(1.5, .4, 0)
)

plot(mt_n, main = "", xlab = "Simulated r values")
mtext(label_A, side = 3, line = 0.5, font = 2, adj = 0)

plot(
  as.vector(geo_dist_n),
  as.vector(gen_dist_n),
  pch  = 20,
  xlab = "Geographic distance (km)",
  ylab = "Genetic distance (CSE)",
  main = ""
)
mtext(label_B, side = 3, line = 0.5, font = 2, adj = 0)
abline(lm(as.vector(gen_dist_n) ~ as.vector(geo_dist_n)), col = "red")

plot(mt_s, main = "", xlab = "Simulated r values")
mtext(label_C, side = 3, line = 0.5, font = 2, adj = 0)

plot(
  as.vector(geo_dist_s),
  as.vector(gen_dist_s),
  pch  = 20,
  xlab = "Geographic distance (km)",
  ylab = "Genetic distance (CSE)",
  main = ""
)
mtext(label_D, side = 3, line = 0.5, font = 2, adj = 0)
abline(lm(as.vector(gen_dist_s) ~ as.vector(geo_dist_s)), col = "red")
```

![](../figures/knitted_mds/01-ibd-1.png)<!-- -->

``` r
save_pub_plot("FigS2_IBD_Mantel.pdf", width = 6.5, height = 6.5)
```

# Mantel Correlogram

``` r
set.seed(2026)  # correlogram permutations
# define your exact breakpoints (in km)
breaks <- c(0, 5, 10, 20, 40, 50, 100, 200, 300, 400, 500)

# Northern cluster correlogram with custom classes
mc_n <- mantel.correlog(
  D.eco     = gen_dist_n,
  D.geo     = geo_dist_n,
  break.pts = breaks,
  nperm     = 999,
  mult      = "holm",
  r.type    = "pearson",
  progressive= TRUE
)

# Southern cluster correlogram with the same classes
mc_s <- mantel.correlog(
  D.eco     = gen_dist_s,
  D.geo     = geo_dist_s,
  break.pts = breaks,
  nperm     = 999,
  mult      = "holm",
  r.type    = "pearson",
  progressive= TRUE
)

par(mfrow = c(1, 2), mar = c(4, 4, 3, 1))
plot(mc_n, main = "Northern correlogram", xlab = "Distance class midpoint (km)", ylab = "Mantel’s r", font.main = 2)
plot(mc_s, main = "Southern correlogram", xlab = "Distance class midpoint (km)", ylab = "Mantel’s r", font.main = 2)
```

![](../figures/knitted_mds/01-ibd_correlogram-1.png)<!-- -->

``` r
save_pub_plot("FigS3_Mantel_correlograms.pdf", width = 6.5, height = 4)
```

# Linearized FST (alternative genetic distance, for comparison with CSE)

Pairwise Weir & Cockerham (1984) FST between the 67 modelled sites,
linearized as FST/(1 − FST). Self-contained: re-reads the genotypes and
uses **all** individuals at each site (no random subsampling), so the
result is reproducible; the Weir & Cockerham estimator corrects for
unequal sample sizes. Reads the modelled pairs from
`../data/final_CSE_table.csv` (read only) and writes a separate file,
`../input/Gff_FST_linearized.csv` (site1, site2, cluster, FST, FST_lin).
The model fitted to linearized FST is in `05_RFmodel_CSE.Rmd`, section
10.

## Compute and save (runs on the first knit only; may take 10–30 minutes)

If `../input/Gff_FST_linearized.csv` already exists, this chunk skips
the computation, so later knits are fast and never overwrite it.

``` r
fst_file <- "../input/Gff_FST_linearized.csv"

if (!file.exists(fst_file)) {
  # genotypes, with site as population
  Gff.genind <- read.genepop("../input/Gff_11loci_allsites_genepop.gen", ncode = 3)
  Gff <- read.csv("../input/Gff_11loci_allsites_indinfo.txt", header = TRUE, sep = "\t")
  pop(Gff.genind) <- as.factor(Gff$SiteCode)

  # modelled site pairs
  final_cse <- read.csv("../data/final_CSE_table.csv")
  final_sites <- sort(unique(c(final_cse$site1, final_cse$site2)))

  # all individuals at the 67 modelled sites
  gen_fst <- Gff.genind[pop(Gff.genind) %in% final_sites]
  pop(gen_fst) <- droplevels(pop(gen_fst))

  # pairwise Weir & Cockerham FST
  fst_mat <- as.matrix(pairwise.WCfst(genind2hierfstat(gen_fst)))

  # keep the 1,091 modelled pairs; FST columns only
  fst_pairs <- final_cse %>%
    transmute(site1, site2, cluster = cluster1,
              FST     = fst_mat[cbind(site1, site2)],
              FST_lin = FST / (1 - FST))

  write.csv(fst_pairs, fst_file, row.names = FALSE)
} else {
  message("Exists, not recomputed: ", fst_file)
}
```

    ## Exists, not recomputed: ../input/Gff_FST_linearized.csv

## Compare CSE and linearized FST (Supplementary Table)

``` r
fst_pairs <- read.csv("../input/Gff_FST_linearized.csv")
final_cse <- read.csv("../data/final_CSE_table.csv")

# join CSE in memory only
d_all <- inner_join(fst_pairs, final_cse[, c("site1", "site2", "CSE")], by = c("site1", "site2"))
stopifnot(nrow(d_all) == 1091)

# symmetric distance matrix from a pair table, for Mantel tests
pair_matrix <- function(d, value) {
  s <- sort(unique(c(d$site1, d$site2)))
  m <- matrix(0, length(s), length(s), dimnames = list(s, s))
  m[cbind(d$site1, d$site2)] <- d[[value]]
  m[cbind(d$site2, d$site1)] <- d[[value]]
  as.dist(m)
}

set.seed(20261210)
cse_fst_table <- bind_rows(lapply(c("north", "south"), function(cl) {
  d <- d_all[d_all$cluster == cl, ]
  mt <- mantel(pair_matrix(d, "CSE"), pair_matrix(d, "FST_lin"),
               method = "pearson", permutations = 999)
  data.frame(
    cluster      = cl,
    n_sites      = length(unique(c(d$site1, d$site2))),
    n_pairs      = nrow(d),
    CSE_mean     = mean(d$CSE),
    CSE_range    = sprintf("%.2f-%.2f", min(d$CSE), max(d$CSE)),
    FSTlin_mean  = mean(d$FST_lin),
    FSTlin_range = sprintf("%.3f-%.3f", min(d$FST_lin), max(d$FST_lin)),
    Pearson_r    = cor(d$CSE, d$FST_lin),
    Spearman_rho = cor(d$CSE, d$FST_lin, method = "spearman"),
    Mantel_r     = mt$statistic,
    Mantel_p     = mt$signif
  )
}))
cse_fst_table
```

    ##   cluster n_sites n_pairs  CSE_mean CSE_range FSTlin_mean FSTlin_range
    ## 1   north      35     595 0.3739057 0.16-0.57  0.08986051 -0.009-0.394
    ## 2   south      32     496 0.4218868 0.14-0.68  0.18855651 -0.003-0.817
    ##   Pearson_r Spearman_rho  Mantel_r Mantel_p
    ## 1 0.8583520    0.8984897 0.8583520    0.001
    ## 2 0.7181811    0.7451977 0.7181811    0.001

``` r
p_fst <- ggplot(d_all, aes(x = CSE, y = FST_lin, color = cluster)) +
  geom_point(alpha = 0.5) +
  geom_smooth(method = "lm", se = FALSE) +
  scale_color_manual(values = cluster_colors) +
  labs(x = "CSE", y = "Linearized FST, FST/(1 - FST)", color = "Cluster") +
  theme_classic()
p_fst
```

    ## `geom_smooth()` using formula = 'y ~ x'

![](../figures/knitted_mds/01-fst-compare-1.png)<!-- -->

``` r
fig_file <- file.path(pub_dir, "FigSx_CSE_vs_FSTlin.pdf")
if (!file.exists(fig_file)) ggsave(fig_file, plot = p_fst, width = 6, height = 4.5, bg = "white")
```

    ## `geom_smooth()` using formula = 'y ~ x'
