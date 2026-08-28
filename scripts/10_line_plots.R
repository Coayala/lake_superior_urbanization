library(patchwork)
library(tidyverse)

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

# Line plots ----

water_vars <- metadata_water %>% 
  select(Site, Date, all_of(water_mantel$env)) %>% 
  pivot_longer(!c(Site, Date), names_to = 'env', values_to = 'values')

sediment_vars <- metadata_sediment %>% 
  select(Site, Date, all_of(sediment_mantel$env)) %>%
  select(-Temperature, -urbanization_percent, -Phytoplankton_content) %>% 
  pivot_longer(!c(Site, Date), names_to = 'env', values_to = 'values')

rbind(water_vars, sediment_vars) %>% 
  arrange(Site, env, Date) %>% 
  write_csv('env_time_variation.csv')

env_vars_plot <- rbind(water_vars, sediment_vars) %>% 
  filter(env == 'Phytoplankton_content') %>% 
  mutate(phyto_bin = case_when(values < 4000 ~ 'Low phyto',
                               between(values, 4000, 10000) ~ 'Medium phyto',
                               values > 10000 ~ 'High phyto'),
         phyto_bin = factor(phyto_bin, levels = c('Low phyto', 'Medium phyto',
                                                  'High phyto')),
         bloom = case_when(
           between(Date, ymd(20230911), ymd(20231002)) ~ 'Bloom'
         )) %>% 
  ggplot(aes(x = Date,
             y = values)) +
  geom_line(aes(group = Site,
                color = Site),
            linewidth = 1) +
  geom_point(aes(color = Site,
                 fill = phyto_bin),
             size = 4,
             shape = 21) +
  facet_grid(rows = vars(env),
             scales = 'free_y',
             switch = 'y') +
  paletteer::scale_color_paletteer_d('nationalparkcolors::ArcticGates') +
  scale_fill_brewer(palette = 'Dark2') +
  theme_bw() 

env_vars_plot