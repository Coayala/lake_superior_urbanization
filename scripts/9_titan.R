library(vegan)
library(TITAN2)
library(ggh4x)
library(patchwork)
library(tidyverse)

source('scripts/my_functions.R')

# Load data ----

metadata_water <- read_csv('data/processed/metadata_water_imputted.csv') %>% 
  mutate(phyto_bin = case_when(phyto <= 3000 ~ 'Low phyto',
                               between(phyto, 3000, 9000) ~ 'Medium phyto',
                               phyto > 9000 ~ 'High phyto'),
         urbanization = factor(urbanization, 
                               levels = c('Low (< 20%)', 'Medium (20% - 50%)',
                                          'High (> 50%)')),
         phyto_bin = factor(phyto_bin, levels = c('Low phyto', 'Medium phyto',
                                                  'High phyto')),
         Site = factor(Site, levels = c('PO', 'AL', 'NO', 'KI', 'BA', 'MI')))

metadata_sediment <- read_csv('data/processed/metadata_sediment_imputted.csv') %>% 
  mutate(phyto_bin = case_when(phyto <= 3000 ~ 'Low phyto',
                               between(phyto, 3000, 9000) ~ 'Medium phyto',
                               phyto > 9000 ~ 'High phyto'),
         urbanization = factor(urbanization, 
                               levels = c('Low (< 20%)', 'Medium (20% - 50%)',
                                          'High (> 50%)')),
         phyto_bin = factor(phyto_bin, levels = c('Low phyto', 'Medium phyto',
                                                  'High phyto')),
         Site = factor(Site, levels = c('PO', 'AL', 'NO', 'KI', 'BA', 'MI')))


fticr_water <- read_csv('data/processed/fticr_water_features.csv') 

fticr_sediment <- read_csv('data/processed/fticr_sediment_features.csv')

micro_water <- read_csv('data/processed/asv_16s_water_features.csv')
micro_sediment <- read_csv('data/processed/asv_16s_sediment_features.csv')

algae_water <- read_csv('data/processed/algae_18s_water_features.csv')
algae_sediment <- read_csv('data/processed/algae_18s_sediment_features.csv')

# Filtering data ----

fticr_water_filt <- fticr_water %>% 
  column_to_rownames(var = 'Molecular_Formula') %>% 
  # select(-PO_W_07_26_2023) %>%
  filter_data(., min_count = 12)

fticr_sediment_filt <- fticr_sediment %>% 
  column_to_rownames(var = 'Molecular_Formula') %>% 
  filter_data(., min_count = 12)

micro_water_filt <- micro_water %>% 
  column_to_rownames(var = 'ASV_ID') %>% 
  filter_data(., min_count = 5) 

micro_sediment_filt <- micro_sediment %>% 
  column_to_rownames(var = 'ASV_ID') %>% 
  filter_data(., min_count = 5)

algae_water_filt <- algae_water %>% 
  column_to_rownames(var = 'ASV_ID') %>% 
  filter_data(., min_count = 5) 

algae_sediment_filt <- algae_sediment %>% 
  column_to_rownames(var = 'ASV_ID') %>% 
  filter_data(., min_count = 5) 

# Normalizing data ----

fticr_water_norm <- decostand(t(fticr_water_filt), method = 'total')
fticr_sediment_norm <- decostand(t(fticr_sediment_filt), method = 'total')

micro_water_norm <- decostand(t(micro_water_filt), method = 'total')
micro_sediment_norm <- decostand(t(micro_sediment_filt), method = 'total')

algae_water_norm <- decostand(t(algae_water_filt), method = 'total')
algae_sediment_norm <- decostand(t(algae_sediment_filt), method = 'total') 

# Indicators algal blooms ----

bloom_vals <- metadata_water %>% 
  select(SampleID, phyto) %>% 
  column_to_rownames(var = 'SampleID')

print('######## Starting FTICR water')

fticr_bloom_titan <- titan(bloom_vals[rownames(fticr_water_norm),],
                           fticr_water_norm,
                           ncpus = 5,
                           memory = TRUE)

write_rds(fticr_bloom_titan, 'outputs/fticr_bloom_titan.rds')

print('######## Starting Micro water')

micro_bloom_titan <- titan(bloom_vals[rownames(micro_water_norm),],
                           micro_water_norm,
                           ncpus = 5,
                           memory = TRUE)

write_rds(micro_bloom_titan, 'outputs/micro_bloom_titan.rds')

print('######## Starting Algae water')

algae_bloom_titan <- titan(bloom_vals[rownames(algae_water_norm),],
                           algae_water_norm,
                           ncpus = 5,
                           memory = TRUE)

write_rds(algae_bloom_titan, 'outputs/algae_bloom_titan.rds')

fticr_bloom_titan <- read_rds('outputs/fticr_bloom_titan.rds')
micro_bloom_titan <- read_rds('outputs/micro_bloom_titan.rds')
algae_bloom_titan <- read_rds('outputs/algae_bloom_titan.rds')

# Indicators of urbanization

# Indicators algal blooms ----

urb_vals <- metadata_sediment %>% 
  select(SampleID, land_use_perc) %>% 
  column_to_rownames(var = 'SampleID')

print('######## Starting FTICR sediment')

fticr_urb_titan <- titan(urb_vals[rownames(fticr_sediment_norm),],
                           fticr_sediment_norm,
                           ncpus = 5,
                           memory = TRUE)

write_rds(fticr_urb_titan, 'outputs/fticr_urb_titan.rds')

print('######## Starting Micro sediment')

micro_urb_titan <- titan(urb_vals[rownames(micro_sediment_norm),],
                           micro_sediment_norm,
                           ncpus = 5,
                           memory = TRUE)

write_rds(micro_urb_titan, 'outputs/micro_urb_titan.rds')

print('######## Starting Algae sediment')

algae_urb_titan <- titan(urb_vals[rownames(algae_sediment_norm),],
                           algae_sediment_norm,
                           ncpus = 5,
                           memory = TRUE)

write_rds(algae_urb_titan, 'outputs/algae_urb_titan.rds')

fticr_urb_titan <- read_rds('outputs/fticr_urb_titan.rds')
micro_urb_titan <- read_rds('outputs/micro_urb_titan.rds')
algae_urb_titan <- read_rds('outputs/algae_urb_titan.rds')

# Check the results ----

zz <- extract_ridges_data(algae_bloom_titan)
plot_taxa_ridges(algae_bloom_titan)

xlim <- grDevices::extendrange(range(zz$chk_pts), f = 0.05)
xmin <- xlim[1]
xmax <- xlim[2]

ridge_plot <- zz %>% 

  ggplot(aes(x = chk_pts,
             y = reorder(id, -Q50, median),
             fill = zscore)) +
  ggridges::geom_density_ridges(
    quantile_lines = FALSE, 
    quantiles = 2,
    vline_color = "black",
    vline_linetype = 2, 
    color = NA,
    alpha = 0.6,
  )  +
  scale_x_continuous(breaks = scales::pretty_breaks(6), 
                     limits = xlim) +
  facet_grid(rows = vars(direction),
             scales = 'free_y',
             space = 'free_y') +
  theme_bw() 

ridge_plot
