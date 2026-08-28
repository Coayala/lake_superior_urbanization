library(vegan)
library(ggcor)
library(patchwork)
library(tidyverse)

source('scripts/my_functions.R')

# Load data ----

metadata_water <- read_csv('data/processed/metadata_water_imputted.csv') %>% 
  mutate(urbanization = factor(urbanization, 
                               levels = c('Low (< 20%)', 'Medium (20% - 50%)',
                                          'High (> 50%)')),
         phyto_bin = factor(phyto_bin, levels = c('Low phyto', 'Medium phyto',
                                                  'High phyto')),
         Site = factor(Site, levels = c('PO', 'AL', 'NO', 'KI', 'BA', 'MI'))) %>% 
  select(-c(Ba, Sr, Si, Zn, K, Mo, days_passed)) %>% 
  rename(urbanization_percent = land_use_perc, Phytoplankton_biovolume = phyto) 

metadata_sediment <- read_csv('data/processed/metadata_sediment_imputted.csv') %>% 
  mutate(urbanization = factor(urbanization, 
                               levels = c('Low (< 20%)', 'Medium (20% - 50%)',
                                          'High (> 50%)')),
         phyto_bin = factor(phyto_bin, levels = c('Low phyto', 'Medium phyto',
                                                  'High phyto')),
         Site = factor(Site, levels = c('PO', 'AL', 'NO', 'KI', 'BA', 'MI'))) %>% 
  select(-days_passed) %>%
  rename(urbanization_percent = land_use_perc, Phytoplankton_biovolume = phyto)

fticr_water <- read_csv('data/processed/fticr_water_features.csv')
fticr_sediment <- read_csv('data/processed/fticr_sediment_features.csv')

micro_water <- read_csv('data/processed/asv_16s_water_features.csv')
micro_sediment <- read_csv('data/processed/asv_16s_sediment_features.csv')

algae_water <- read_csv('data/processed/algae_18s_water_features.csv')
algae_sediment <- read_csv('data/processed/algae_18s_sediment_features.csv')


# Filtering data ----

fticr_water_filt <- fticr_water %>% 
  column_to_rownames(var = 'Molecular_Formula') %>% 
  filter_data(., min_count = 3)

fticr_sediment_filt <- fticr_sediment %>% 
  column_to_rownames(var = 'Molecular_Formula') %>% 
  filter_data(., min_count = 3)

micro_water_filt <- micro_water %>% 
  column_to_rownames(var = 'ASV_ID') %>% 
  filter_data(., min_count = 3)

micro_sediment_filt <- micro_sediment %>% 
  column_to_rownames(var = 'ASV_ID') %>% 
  filter_data(., min_count = 3) 

algae_water_filt <- algae_water %>% 
  column_to_rownames(var = 'ASV_ID') %>% 
  filter_data(., min_count = 3) 

algae_sediment_filt <- algae_sediment %>% 
  column_to_rownames(var = 'ASV_ID') %>% 
  filter_data(., min_count = 3) 

## Normalizing data ----

fticr_water_norm <- decostand(t(fticr_water_filt), method = 'total')
fticr_sediment_norm <- decostand(t(fticr_sediment_filt), method = 'total')

micro_water_norm <- decostand(t(micro_water_filt), method = 'rclr', pseudocount = 1)
rownames(micro_water_norm) <- rownames(t(micro_water_filt))
colnames(micro_water_norm) <- colnames(t(micro_water_filt))

micro_sediment_norm <- decostand(t(micro_sediment_filt), method = 'rclr', pseudocount = 1)
rownames(micro_sediment_norm) <- rownames(t(micro_sediment_filt))
colnames(micro_sediment_norm) <- colnames(t(micro_sediment_filt))

algae_water_norm <- decostand(t(algae_water_filt), method = 'rclr', pseudocount = 1)
rownames(algae_water_norm) <- rownames(t(algae_water_filt))
colnames(algae_water_norm) <- colnames(t(algae_water_filt))

algae_sediment_norm <- decostand(t(algae_sediment_filt), method = 'rclr', pseudocount = 1) 
rownames(algae_sediment_norm) <- rownames(t(algae_sediment_filt))
colnames(algae_sediment_norm) <- colnames(t(algae_sediment_filt))

# Mantel correlations ----

set.seed(333)

fticr_water_mantel <- calculate_mantel(spec_name = 'OM\n(FTICR-MS)',
                                       spec = fticr_water_norm,
                                       env = metadata_water,
                                       mantel_method = 'spearman')

water_cor <- metadata_water %>% 
  select(-c(SampleID, Date, urbanization, Site, phyto_bin)) %>% 
  rstatix::cor_test() %>% 
  mutate(dataset = 'water')

fticr_sediment_mantel <- calculate_mantel(spec_name = 'OM\n(FTICR-MS)',
                                          spec = fticr_sediment_norm,
                                          env = metadata_sediment,
                                          mantel_method = 'spearman')

sediment_cor <- metadata_sediment %>% 
  select(-c(SampleID, Date, urbanization, Site, phyto_bin)) %>% 
  rstatix::cor_test() %>% 
  mutate(dataset = 'sediment')

rbind(water_cor, sediment_cor) %>% 
  write_csv('outputs/tables/table_1.csv')

micro_water_mantel <- calculate_mantel(spec_name = 'Bacteria/Archaea\n(16S)',
                                       spec = micro_water_norm,
                                       env = metadata_water,
                                       spec_method = "euclidean",
                                       mantel_method = 'spearman')

micro_sediment_mantel <- calculate_mantel(spec_name = 'Bacteria/Archaea\n(16S)',
                                          spec = micro_sediment_norm,
                                          env = metadata_sediment,
                                          spec_method = "euclidean",
                                          mantel_method = 'spearman')

algae_water_mantel <- calculate_mantel(spec_name = 'Algae\n(18S)',
                                       spec = algae_water_norm,
                                       env = metadata_water,
                                       spec_method = "euclidean",
                                       mantel_method = 'spearman')

algae_sediment_mantel <- calculate_mantel(spec_name = 'Algae\n(18S)',
                                          spec = algae_sediment_norm,
                                          env = metadata_sediment,
                                          spec_method = "euclidean",
                                          mantel_method = 'spearman')

# Pearson correlations ----

metadata_water_mat <- metadata_water %>% 
  select(SampleID, where(is.numeric)) %>% 
  column_to_rownames(var = 'SampleID') 

metadata_sediment_mat <- metadata_sediment %>% 
  select(SampleID, where(is.numeric)) %>%
  column_to_rownames(var = 'SampleID') 

water_mantel <- rbind(fticr_water_mantel, micro_water_mantel, algae_water_mantel) %>% 
  mutate(r_stat = ifelse(p.value >= 0.05, NA, r)) %>% 
  drop_na(r_stat)

# Mixed correlation plots ----

cor(metadata_water_mat) %>% 
  as.data.frame() %>%  
  rownames_to_column(var = ' ') %>% 
  write_csv('water_env_cors.csv')

cor(metadata_sediment_mat) %>% 
  as.data.frame() %>%  
  rownames_to_column(var = ' ') %>% 
  write_csv('sediment_env_cors.csv')

water_cor_plot <- quickcor(metadata_water_mat, type = 'upper',
                           cluster = TRUE) +
  geom_circle2() +
  scale_fill_distiller(palette = 'RdBu', limits = c(-1, 1), direction = 1,
                       name = 'Pearson correlation - Env. variables') +
  add_link(water_mantel,
           aes(color = r_stat, size = abs(r)),
           extra.params = extra_params(
             spec.label = text_params(size = 2)
           )) +
  scale_color_distiller(palette = 'PuOr', limits = c(-.5, .5),
                        name = 'Mantel correlation') +
  scale_size_continuous(range = c(.2, 2), limits = c(0, 0.4)) +
  guides(size = 'none') +
  coord_equal(clip = 'off') +
  theme(axis.text.x = element_text(size = 5),
        axis.text.y = element_text(size = 5),
        legend.text = element_text(size = 7),
        legend.title = element_text(size = 8),
        plot.margin = margin(1,1,1,30, unit = 'pt'))

water_cor_plot

sediment_mantel <- rbind(fticr_sediment_mantel, micro_sediment_mantel, algae_sediment_mantel) %>% 
  mutate(r_stat = ifelse(p.value >= 0.05, NA, r)) %>% 
  drop_na(r_stat)

rbind(water_mantel %>% mutate(compartment = 'Water'),
      sediment_mantel %>% mutate(compartment = 'Sediment')) %>% 
  write_csv('mantel_res.csv')

sediment_cor_plot <- quickcor(metadata_sediment_mat, type = 'upper', 
                              cluster = TRUE) +
  geom_circle2() +
  scale_fill_distiller(palette = 'RdBu', limits = c(-1, 1), direction = 1,
                       name = 'Pearson correlation - Env. variables') +
  add_link(sediment_mantel,
           aes(color = r_stat, size = abs(r)),
           extra.params = extra_params(
             spec.label = text_params(size = 2)
           )) +
  scale_color_distiller(palette = 'PuOr', limits = c(-.5, .5),
                        name = 'Mantel correlation') +
  scale_size_continuous(range = c(.2, 2), limits = c(0, 0.4)) +
  guides(size = 'none') +
  coord_equal(clip = 'off') +
  theme(axis.text.x = element_text(size = 5),
        axis.text.y = element_text(size = 5),
        legend.text = element_text(size = 7),
        legend.title = element_text(size = 8),
        plot.margin = margin(1,1,1,10, unit = 'pt'))

sediment_cor_plot

## Diversity and Richness

micro_water_norm <- decostand(t(micro_water_filt), method = 'total')
micro_sediment_norm <- decostand(t(micro_sediment_filt), method = 'total')

algae_water_norm <- decostand(t(algae_water_filt), method = 'total')
algae_sediment_norm <- decostand(t(algae_sediment_filt), method = 'total') 


# Number of taxa ----

mat_list_raw <- list(Water_FTICR = fticr_water %>% 
                       column_to_rownames(var = 'Molecular_Formula') %>% 
                       t(),
                     Sediment_FTICR = fticr_sediment %>% 
                       column_to_rownames(var = 'Molecular_Formula') %>% 
                       t(),
                     Water_16S = micro_water  %>% 
                       column_to_rownames(var = 'ASV_ID') %>% 
                       t(),
                     Sediment_16S = micro_sediment %>% 
                       column_to_rownames(var = 'ASV_ID') %>% 
                       t(),
                     Water_18S = algae_water %>% 
                       column_to_rownames(var = 'ASV_ID') %>% 
                       t(),
                     Sediment_18S = algae_sediment %>% 
                       column_to_rownames(var = 'ASV_ID') %>% 
                       t())

mat_list <- list(Water_FTICR = fticr_water_norm,
                 Sediment_FTICR = fticr_sediment_norm,
                 Water_16S = micro_water_norm,
                 Sediment_16S = micro_sediment_norm,
                 Water_18S = algae_water_norm,
                 Sediment_18S = algae_sediment_norm)

num_features <- imap(mat_list_raw, function(df, nm){
  
  names <- str_split(nm, pattern = '_') %>% unlist()
  
  specnumber(df) %>% 
    as.data.frame() %>% 
    rename_with(~'n') %>% 
    mutate(dataset = names[2],
           sample_type = names[1])
}) %>% reduce(rbind)

num_features_plot <- num_features %>% 
  ggplot() +
  geom_boxplot(aes(x = sample_type,
                   y = n,
                   fill = sample_type)) +
  scale_fill_manual(values = c('orange3', 'steelblue')) +
  facet_wrap(~ dataset,
             scales = 'free_y') +
  labs(y = 'Number of features') +
  theme_bw() +
  theme(panel.grid = element_blank(),
        axis.text.y = element_text(size = 6),
        axis.text.x = element_text(size = 6, angle = 45, hjust = 1),
        axis.title.y = element_text(size = 7),
        axis.title.x = element_blank(),
        strip.text.x = element_text(size = 7),
        legend.position = 'bottom',
        legend.key.spacing = unit(0.5, 'lines'),
        plot.title = element_text(size = 7, face = 'bold', hjust = 0.5),
        legend.title = element_blank(),
        legend.text = element_text(size = 6),
        legend.title.position = 'top',
        legend.key.size = unit(0.5, 'lines'))


num_features_plot

num_features %>% 
  group_by(dataset, sample_type) %>% 
  summarise(mean = mean(n),
            sd = sd(n))


length(unique(c(algae_water$ASV_ID, algae_sediment$ASV_ID)))

diversity_df <- imap(mat_list, function(df, nm){
  
  names <- str_split(nm, pattern = '_') %>% unlist()
  
  data.frame(
    SampleID = rownames(df),
    Shannon = diversity(df, index = c('shannon'))
  ) %>% 
    mutate(dataset = names[2],
           sample_type = names[1])
  
}) %>% reduce(rbind)

filt_list <- list(Water_FTICR = fticr_water_filt,
                  Sediment_FTICR = fticr_sediment_filt,
                  Water_16S = micro_water_filt,
                  Sediment_16S = micro_sediment_filt,
                  Water_18S = algae_water_filt,
                  Sediment_18S = algae_sediment_filt)

chao_df <- imap(filt_list, function(df, nm){
  
  names <- str_split(nm, pattern = '_') %>% unlist()
  
  data.frame(
    SampleID = rownames(t(df)),
    Chao1 = estimateR(t(df))['S.chao1',]
  ) %>% 
    mutate(dataset = names[2],
           sample_type = names[1])
  
}) %>% reduce(rbind)

all_div <- left_join(diversity_df, chao_df)

all_div_plot <- all_div %>% 
  pivot_longer(c(Shannon, Chao1), names_to = 'Index', values_to = 'value') %>% 
  ggplot() +
  geom_boxplot(aes(x = sample_type,
                   y = value,
                   fill = sample_type),
               show.legend = FALSE) +
  scale_fill_manual(values = c('orange3', 'steelblue')) +
  facet_wrap2(~ Index + dataset,
              scales = 'free_y',
              strip = strip_nested()) +
  labs(y = 'Diversity index') +
  theme_bw() +
  theme(panel.grid = element_blank(),
        axis.text.y = element_text(size = 6),
        axis.text.x = element_text(size = 6, angle = 45, hjust = 1),
        axis.title.y = element_text(size = 7),
        axis.title.x = element_blank(),
        strip.text.x = element_text(size = 7),
        legend.position = 'bottom',
        legend.key.spacing = unit(0.5, 'lines'),
        plot.title = element_text(size = 7, face = 'bold', hjust = 0.5),
        legend.title = element_blank(),
        legend.text = element_text(size = 6),
        legend.title.position = 'top',
        legend.key.size = unit(0.5, 'lines'))

all_div_plot


# Combining final figure ----

lay = '
AC
BD
'

all_plot <- all_div_plot + num_features_plot + 
  free(water_cor_plot) + sediment_cor_plot +
  plot_layout(guides = 'collect', design = lay,
              heights = c(3, 1.5), widths = c(1, 1.5)) +
  plot_annotation(tag_levels = 'A') &
  theme(legend.position = 'bottom',
        legend.title.position = 'top')

all_plot

ggsave('outputs/figures_final/figure_2.png', all_plot, 
       dpi = 300,
       units = 'mm',
       width = 180, 
       height = 200)
