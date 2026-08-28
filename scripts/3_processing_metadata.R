library(patchwork)
library(tidyverse)
library(mice)

land_cover <- read_csv('data/nlcd_percentage_data.csv') %>% 
  select(site, contains('percent')) %>% 
  pivot_longer(!site, names_to = 'land_cover_class', values_to = 'perc') %>% 
  mutate(land_cover_class = str_remove(land_cover_class, 'percent_'))

land_cover_raw <- read_csv('data/nlcd_percentage_data.csv') %>% 
  select(site, contains('percent')) %>% 
  pivot_longer(!site, names_to = 'land_cover_class', values_to = 'perc') %>% 
  mutate(land_cover_class = str_remove(land_cover_class, 'percent_')) %>% 
  group_by(site) %>% 
  filter(str_detect(land_cover_class, 'Developed')) %>% 
  summarise(land_use_perc = sum(perc))

temp_prec <- read_csv('data/site_weather_data.csv') %>% 
  mutate(Date = str_remove(date, '-'),
         Date = ymd(Date)) %>% 
  select(Site = site, Date, Temperature = avg_temp_celsius, Precipitation = prcp)

# Water ----

water_metadata_raw <- read_csv('data/Geochemistry/Geochemistry_LSNERR_water_cleaner_phyto.csv') %>% 
  rename_with(~str_remove(.x, ' \\(.*\\)')) %>%
  select(-total_phyto)

water_metadata_long <- water_metadata_raw %>% 
  select(-`Date Sampled`) %>% 
  mutate(Zn_ICP = str_remove(Zn_ICP, '<'),
         Zn_ICP = as.numeric(Zn_ICP)) %>% 
  pivot_longer(!c(`Sample Name`, Site, Date), names_to = 'Param', values_to = 'measurement') %>% 
  mutate(method = str_remove(Param, '.*_'),
         var = str_remove(Param, '_.*'),
         var = str_replace(var, 'Fe-total', 'Fe'))

check_means <- water_metadata_long %>% 
  ggplot() +
  geom_boxplot(aes(x = Param,
                   y = measurement,
                   fill = method)) +
  facet_wrap(~var,
             scales = 'free') +
  theme_bw()

check_means

check_n_measurements <- water_metadata_long %>% 
  drop_na(measurement) %>% 
  group_by(Param, method, var) %>% 
  count() %>% 
  ggplot() +
  geom_col(aes(x = Param,
               y = n,
               fill = method)) +
  facet_wrap(~var,
             scales = 'free_x') +
  theme_bw()

check_n_measurements

## Keeping only selected measurements ----

# PO4 is not kept because it was measured for few samples. Same for NO2 and NO3
# Getting all samples from all datasets 

fticr_samps_water <- read_csv('data/processed/fticr_water_features.csv') %>% 
  pivot_longer(!Molecular_Formula, names_to = 'SampleID', values_to = 'value') %>% 
  select(SampleID) %>% 
  distinct()

micro_samps_water <- read_csv('data/processed/asv_16s_water_features.csv') %>% 
  pivot_longer(!ASV_ID, names_to = 'SampleID', values_to = 'value') %>% 
  select(SampleID) %>% 
  distinct()

algal_samps_water <- read_csv('data/processed/algae_18s_water_features.csv') %>% 
  pivot_longer(!ASV_ID, names_to = 'SampleID', values_to = 'value') %>% 
  select(SampleID) %>% 
  distinct()

all_samps_water <- rbind(fticr_samps_water,
                         micro_samps_water,
                         algal_samps_water) %>% 
  distinct() %>% 
  mutate(Date = str_remove_all(SampleID, '.*_W_'),
         Date = str_remove_all(Date, '_'),
         Date = mdy(Date))

phytoplankton_data <- read_csv('data/sc_mainsites_obs_with_phyto.csv') %>% 
  mutate(
    date_sampled = mdy(date_sampled),
    Sample_Name = str_c(
      site, "_W_",
      str_pad(month(date_sampled), 2, pad = "0"), "_",
      str_pad(day(date_sampled), 2, pad = "0"), "_",
      year(date_sampled)
    )
  ) %>% 
  select(Sample_Name, phyto = SUM_PHYTO_BV)

metadata_water <- water_metadata_raw %>%
  mutate(Date = mdy(str_remove_all(Date, '_'))) %>% 
  select(SampleID = `Sample Name`, Site, Date, Chlorophyll = `Chl-a_lab`, Conductivity = Cond_lab,
         pH = pH_lab, IC, TOC, TC, TDS = TDS_lab, TN, 
         Al = Al_ICP, Ba = Ba_ICP, Br = Br_IC, Ca = Ca_IC, Cl = Cl_IC, Cu = Cu_ICP, 
         `F` = F_IC, Fe = Fe_ICP, K = K_IC, Li = Li_IC, Mg = Mg_IC, Mn = Mn_ICP, 
         Mo = Mo_ICP, Na = Na_IC, P = P_ICP, S = S_ICP, Si = Si_ICP, Sr = Sr_ICP,
         Zn = Zn_ICP, NH4 = NH4_IC, SO4 = SO4_IC, 
         Salinity = Salinity_lab, Turbidity = Turbidity_lab) %>% 
  full_join(all_samps_water) %>% 
  mutate(Site = ifelse(is.na(Site), str_remove(SampleID, '_.*'), Site)) %>% 
  left_join(land_cover_raw, by = c('Site' = 'site')) %>% 
  left_join(temp_prec, by = c('Site', 'Date')) %>% 
  mutate(Zn = str_remove(Zn, '<'),
         Zn = as.numeric(Zn),
         Site = factor(Site, levels = c('BA', 'MI', 'KI', 'NO', 'AL', 'PO')),
         urbanization = case_when(between(land_use_perc, 0, 20) ~ 'Low (< 20%)',
                                  between(land_use_perc, 20, 50) ~ 'Medium (20% - 50%)',
                                  between(land_use_perc, 50, 100) ~ 'High (> 50%)'),
         urbanization = factor(urbanization, 
                               levels = c('Low (< 20%)', 'Medium (20% - 50%)',
                                          'High (> 50%)')),
         days_passed = as.numeric(Date - min(Date))) %>% 
  left_join(phytoplankton_data, by = c('SampleID' = 'Sample_Name')) %>% 
  mutate(phyto = phyto / 1e6)

write_csv(metadata_water, 'data/processed/metadata_water.csv')

water_to_impute <- metadata_water %>% 
  select(-SampleID, -Date, -urbanization, -Salinity, -TDS, -S, 
         -Temperature) %>% 
  mutate(Site = as.factor(Site))

water_missing_vars <- metadata_water %>% 
  select(SampleID, Date, urbanization, Temperature, Site, days_passed)

water_mice <- mice(water_to_impute, 
                   m = 5, 
                   maxit = 50,
                   method = 'pmm',
                   ridge = 1e-4,
                   printFlag = TRUE)

water_complete <- complete(water_mice, 1)

check_plot <- rbind(water_to_impute %>% 
                      pivot_longer(!Site, names_to = 'Param', values_to = 'values') %>% 
                      mutate(set = 'og'),
                    water_complete %>% 
                      pivot_longer(!Site, names_to = 'Param', values_to = 'values') %>% 
                      mutate(set = 'imputted')) %>% 
  ggplot(aes(x = Site,
             y = values,
             color = set)) +
  geom_point(position = position_dodge(.2)) +
  facet_wrap(~Param,
             scales = 'free_y') +
  theme_bw()

check_plot

imputted_water <- water_missing_vars %>% 
  left_join(water_complete) %>% 
  mutate(phyto_bin = case_when(phyto <= 2.5 ~ 'Low phyto',
                               between(phyto, 2.5, 5.5) ~ 'Medium phyto',
                               phyto > 5.5 ~ 'High phyto'))

write_csv(imputted_water, 'data/processed/metadata_water_imputted.csv')

# Sediment ----
sed_n <- read_csv('data/Geochemistry/N_ext_Processed_Mastersheet.csv') %>% 
  filter(str_detect(Sample_Name, 'AL_|BA_|KI_|MI_|NO_|PO_')) %>% 
  select(SampleID = Sample_Name, contains('_mg_per_kg_dry')) %>% 
  rename_with(~str_remove(.x, 'N_mg_per_kg_dry')) %>% 
  mutate(SampleID = str_replace(SampleID, '_\\d_', '_S_'),
         SampleID = str_replace_all(SampleID, '/', '_'),
         SampleID = str_replace(SampleID, '_([0-9])_', '_0\\1_')) %>% 
  group_by(SampleID) %>% 
  summarise(across(c(NH4, NO3), ~mean(.x)))

sed_p <- read_csv('data/Geochemistry/P_ext_Processed_Mastersheet.csv') %>% 
  filter(str_detect(Sample_Name, 'AL_|BA_|KI_|MI_|NO_|PO_')) %>% 
  select(SampleID = Sample_Name, contains('_mg_per_kg_dry')) %>% 
  rename_with(~str_remove(.x, '_Bicarb_mg_per_kg_dry')) %>% 
  mutate(SampleID = str_replace(SampleID, '_\\d_', '_S_'),
         SampleID = str_replace_all(SampleID, '/', '_'),
         SampleID = str_replace(SampleID, '_([0-9])_', '_0\\1_')) %>% 
  group_by(SampleID) %>% 
  summarise(across(c(P), ~mean(.x)))

gwc <- read_csv('data/Geochemistry/GWC_Processed_Mastersheet.csv') %>% 
  filter(type == 'LSNEER_Sed') %>% 
  select(-type)

fticr_samps_sediment <- read_csv('data/processed/fticr_sediment_features.csv') %>% 
  pivot_longer(!Molecular_Formula, names_to = 'SampleID', values_to = 'value') %>% 
  select(SampleID) %>% 
  distinct()

micro_samps_sediment <- read_csv('data/processed/asv_16s_sediment_features.csv') %>% 
  pivot_longer(!ASV_ID, names_to = 'SampleID', values_to = 'value') %>% 
  select(SampleID) %>% 
  distinct()

algal_samps_sediment <- read_csv('data/processed/algae_18s_sediment_features.csv') %>% 
  pivot_longer(!ASV_ID, names_to = 'SampleID', values_to = 'value') %>% 
  select(SampleID) %>% 
  distinct()

all_samps_sediment <- rbind(fticr_samps_sediment,
                            micro_samps_sediment,
                            algal_samps_sediment) %>% 
  distinct()

phyto <- metadata_water %>% 
  select(SampleID, phyto) %>% 
  mutate(SampleID = str_replace(SampleID, '_W_', '_S_'))

metadata_sediment <- sed_n %>% 
  full_join(sed_p, by = 'SampleID') %>% 
  full_join(gwc, by = c('SampleID' = 'Sample_Name')) %>% 
  full_join(all_samps_sediment) %>% 
  mutate(Site = str_remove(SampleID, '_.*'),
         Date = mdy(str_remove(SampleID, '.*_S_')),
         Site = factor(Site, levels = c('BA', 'MI', 'KI', 'NO', 'AL', 'PO'))) %>% 
  left_join(land_cover_raw, by = c('Site' = 'site')) %>%
  left_join(temp_prec, by = c('Site', 'Date')) %>%
  left_join(phyto, by = 'SampleID') %>%
  mutate(urbanization = case_when(between(land_use_perc, 0, 20) ~ 'Low (< 20%)',
                                  between(land_use_perc, 20, 50) ~ 'Medium (20% - 50%)',
                                  between(land_use_perc, 50, 100) ~ 'High (> 50%)'),
         urbanization = factor(urbanization, 
                               levels = c('Low (< 20%)', 'Medium (20% - 50%)',
                                          'High (> 50%)')),
         days_passed = as.numeric(Date - min(Date)))

write_csv(metadata_sediment, 'data/processed/metadata_sediment.csv')

sediment_to_impute <- metadata_sediment %>% 
  select(-SampleID, -Date, -urbanization) %>% 
  mutate(Site = as.factor(Site))

sediment_missing_vars <- metadata_sediment %>% 
  select(SampleID, Date, urbanization, Site, days_passed)

sediment_mice <- mice(sediment_to_impute, 
                   m = 5, 
                   maxit = 50,
                   method = 'pmm',
                   ridge = 1e-4,
                   printFlag = TRUE)

sediment_complete <- complete(sediment_mice, 1)

check_plot <- rbind(sediment_to_impute %>% 
                      pivot_longer(!Site, names_to = 'Param', values_to = 'values') %>% 
                      mutate(set = 'og'),
                    sediment_complete %>% 
                      pivot_longer(!Site, names_to = 'Param', values_to = 'values') %>% 
                      mutate(set = 'imputted')) %>% 
  ggplot(aes(x = Site,
             y = values,
             color = set)) +
  geom_point(position = position_dodge(.2)) +
  facet_wrap(~Param,
             scales = 'free_y') +
  theme_bw()

check_plot

imputted_sediment <- sediment_missing_vars %>% 
  left_join(sediment_complete)  %>% 
  mutate(phyto_bin = case_when(phyto <= 2.5 ~ 'Low phyto',
                               between(phyto, 2.5, 5.5) ~ 'Medium phyto',
                               phyto > 5.5 ~ 'High phyto'))

write_csv(imputted_sediment, 'data/processed/metadata_sediment_imputted.csv')

# Land use cover barplots

colors_land_use <- c(
  Open_Water = '#466b9f',
  Perennial_Ice_Snow = '#d1def8',
  Developed_Open_Space = '#dec5c5',
  Developed_Low_Intensity = '#d99282',
  Developed_Medium_Intensity = '#eb0000',
  Developed_High_Intensity = '#ab0000',
  Barren_Land = '#b3ac9f',
  Deciduous_Forest = '#68ab5f',
  Evergreen_Forest = '#1c5f2c',
  Mixed_Forest = '#b5c58f',
  Shrub_Scrub = '#af963c',
  Herbaceous = '#ccb879',
  Pasture_Hay = '#dfdfc2',
  Cultivated_Crops = '#d1d182',
  Woody_Wetlands = '#a3cc51',
  Emergent_Herbaceous_Wetlands = '#82b3d1'
)

land_cover_barplot <- land_cover %>% 
  mutate(land_cover_class = factor(land_cover_class, levels = names(colors_land_use)),
         perc = perc / 100) %>% 
  ggplot() +
  geom_col(aes(x = site,
               y = perc,
               fill = land_cover_class),
           color = 'black') +
  labs(fill = 'Land Use') +
  scale_y_continuous(labels = scales::percent) +
  scale_fill_manual(values = colors_land_use) +
  theme_bw() +
  theme(panel.grid = element_blank(),
        axis.title = element_blank())

land_cover_barplot

final <- ggplot() + theme_void() + land_cover_barplot +
  plot_layout(nrow = 2, heights = c(1, 1)) +
  plot_annotation(tag_levels = 'A') &
  theme(axis.text = element_text(size = 6),
        legend.key.spacing = unit(0.5, 'lines'),
        plot.title = element_text(size = 7, face = 'bold', hjust = 0.5),
        legend.title = element_text(size = 7),
        legend.text = element_text(size = 6),
        legend.title.position = 'top',
        legend.key.size = unit(0.5, 'lines'))

final

ggsave('outputs/figures/0_land_use.png', final,
       dpi = 300, units = 'mm', width = 180, height = 180)
