library(vegan)
library(rstatix)
library(patchwork)
library(ggh4x)
library(tidyverse)

source('scripts/my_functions.R')

# Load data ----

metadata_water <- read_csv('data/processed/metadata_water_imputted.csv') %>% 
  mutate(phyto_bin = case_when(phyto < 4000 ~ 'Low phyto',
                               between(phyto, 4000, 10000) ~ 'Medium phyto',
                               phyto > 10000 ~ 'High phyto'),
         urbanization = factor(urbanization, 
                               levels = c('Low (< 20%)', 'Medium (20% - 50%)',
                                          'High (> 50%)')),
         phyto_bin = factor(phyto_bin, levels = c('Low phyto', 'Medium phyto',
                                                  'High phyto')),
         Site = factor(Site, levels = c('PO', 'AL', 'NO', 'KI', 'BA', 'MI')))

metadata_sediment <- read_csv('data/processed/metadata_sediment_imputted.csv') %>% 
  mutate(phyto_bin = case_when(phyto < 4000 ~ 'Low phyto',
                               between(phyto, 4000, 10000) ~ 'Medium phyto',
                               phyto > 10000 ~ 'High phyto'),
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

# Normalizing data ----

fticr_water_norm <- decostand(t(fticr_water_filt), method = 'total')
fticr_sediment_norm <- decostand(t(fticr_sediment_filt), method = 'total')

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
                   fill = sample_type)) +
  scale_fill_manual(values = c('orange3', 'steelblue')) +
  facet_wrap2(~ Index + dataset,
              scales = 'free_y',
              strip = strip_nested()) +
  labs(y = 'Diversity index') +
  theme_bw() +
  theme(panel.grid = element_blank(),
        axis.text.y = element_text(size = 6),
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

final_rich_div <- num_features_plot + all_div_plot +
  plot_layout(ncol = 1, heights = c(1, 2), guides = 'collect') +
  plot_annotation(tag_levels = 'A') &
  theme(legend.position = 'bottom')

final_rich_div

ggsave('outputs/figures/s1_rich_div.png', final_rich_div,
       dpi = 300, units = 'mm', width = 180, height = 180)
