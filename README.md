# Phytoplankton Dynamics and Urbanization Gradients Reshape Dissolved Organic Matter and Microbial Networks across a Freshwater Estuary

Christian Ayala-Ortiz[1], Peter A. Birschbach[2], Josue Rodriguez-Ramos[1], William Petersen[3], Caroline Simonsen[3], Andrew Townsend[3], Izabel Stohel[3], Yuliya Farris[1], Aishwarya Santosh Deshpande[1], Anna Turetcaia[1], Tom Weistma[3], William Kew[3], Rosalie Chu[3], Euan D. Reavie[2], Christopher T. Filstrup[2], Hannah Nicklay[4], Emilly B. Graham[1, 3]


1 Biological Sciences Division, Pacific Northwest National Laboratory, Richland, WA, USA 
2 University of Minnesota, Natural Resources Research Institute, Hermantown, MI, USA
3 Environmental Molecular Sciences Laboratory, Pacific Northwest National Laboratory, Richland, WA, USA
4 Division of Extension, Lake Superior National Estuarine Research Reserve, University of Wisconsin – Madison, Superior, WI, USA


## Scripts

Scripts are numbered in the order they are meant to be run; `my_functions.R` holds shared helper functions sourced by the other scripts.

| Script | Purpose |
| --- | --- |
| [1_processing_fticr_formulas.R](scripts/1_processing_fticr_formulas.R) | Reads raw FT-ICR MS Excel outputs, removes blank/adduct contaminants, deduplicates and averages replicates, computes molecular indices (NOSC, GFE, DBE, AI) and compound class assignments, and writes processed peak abundance/annotation tables for water and sediment. |
| [2_processing_microbial_data.R](scripts/2_processing_microbial_data.R) | Processes 16S (bacteria/archaea) and 18S (algae) amplicon ASV tables and taxonomy, filters to LSNERR samples and algal taxa, and writes processed feature tables for water and sediment. |
| [3_processing_metadata.R](scripts/3_processing_metadata.R) | Assembles sample metadata (geochemistry, land cover/urbanization, weather, phytoplankton biovolume) for water and sediment, imputes missing values with `mice`, bins samples by phytoplankton level, and generates a land-use bar plot. |
| [4_ordinations.R](scripts/4_ordinations.R) | Runs NMDS ordinations and PERMANOVA on FT-ICR, 16S, and 18S data, fits environmental variables (`envfit`), and builds NMDS and taxonomic composition figures for water and sediment. |
| [5_cor_mantel.R](scripts/5_cor_mantel.R) | Computes Mantel correlations between each dataset and environmental variables, Pearson correlations among environmental variables, and diversity/richness (Shannon, Chao1) summaries; builds combined correlation and diversity figures. |
| [6_mixomics.R](scripts/6_mixomics.R) | Performs multi-omics integration (DIABLO block sPLS-DA via `mixOmics`) linking FT-ICR, 16S, and 18S data to phytoplankton bloom status (water) and urbanization level (sediment), including tuning, performance evaluation, loadings, and TITAN indicator results, culminating in final figures. |
| [7_networks.R](scripts/7_networks.R) | Builds SparCC correlation networks (bootstrapped, stability-filtered) across FT-ICR molecular classes, microbial genera, and algal genera within water phytoplankton bins, computes network statistics, and plots networks and edge-type summaries. |
| [8_profiles.R](scripts/8_profiles.R) | Generates supplementary richness/diversity summary figures (feature counts, Shannon, Chao1) across datasets and sample types. |
| [9_titan.R](scripts/9_titan.R) | Runs TITAN2 threshold indicator analyses to identify taxa/features responding to phytoplankton blooms (water) and urbanization (sediment) for FT-ICR, 16S, and 18S datasets, saving results as RDS files and ridge plots. |
| [10_line_plots.R](scripts/10_line_plots.R) | Plots time-series of environmental variables (e.g., phytoplankton content) by site, highlighting bloom periods. |
| [my_functions.R](scripts/my_functions.R) | Shared helper functions used across scripts: adduct resolution, data filtering/normalization, NMDS/PERMANOVA/Mantel calculations, multi-omics data preparation, correlation utilities, taxonomy aggregation, and TITAN2 result extraction. |
