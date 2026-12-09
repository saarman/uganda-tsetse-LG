Input Directory

Small input files tracked in git. Large inputs live on CHPC (see data/README.md).

Pairwise CSE table

Gff_11loci_68sites_cse.csv is the pairwise CSE table (Cavalli-Sforza and Edwards chord distance) produced by scripts/01_PCA_diversity_CSE.Rmd. It contains 68 sites and 1,123 within-cluster pairs, and is the version used to build the model input Gff_cse_envCostPaths.csv.

Site 50-KB is removed in all downstream analyses, leaving 67 sites and 1,091 pairs, because it is geographically isolated (146 km from the nearest other site) and distinct in mitochondrial DNA (Beadell et al. 2010). The 1,091 CSE values used in all modelling are also saved in data/final_CSE_table.csv.
