library(vegan)
library(ggstar)
library(rstatix)
library(patchwork)
library(ggh4x)
library(ggtree)
library(dendextend)
library(tidyverse)

source('scripts/my_functions.R')

# Load data ----

metadata_water <- read_csv('data/processed/metadata_water_imputted.csv') %>% 
  mutate(urbanization = factor(urbanization, 
                               levels = c('Low (< 20%)', 'Medium (20% - 50%)',
                                          'High (> 50%)')),
         phyto_bin = factor(phyto_bin, levels = c('Low phyto', 'Medium phyto',
                                                  'High phyto')),
         Site = factor(Site, levels = c('PO', 'AL', 'NO', 'KI', 'BA', 'MI')))

metadata_sediment <- read_csv('data/processed/metadata_sediment_imputted.csv') %>% 
  mutate(urbanization = factor(urbanization, 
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

fticr_annot <- read_csv('data/processed/fticr_peak_annotation.csv') %>% 
  dplyr::select(FeatureID = Molecular_Formula, annot = Class) %>% 
  mutate(annot = ifelse(is.na(annot), 'Other', annot),
         annot = fct_relevel(annot, 'Other', after = Inf))

micro_tax <- read_csv('data/processed/asv_16s_taxonomy.csv') %>% 
  mutate(Class = ifelse(is.na(Class), 
                        glue::glue('Undetermined class of {Phylum}'), 
                        Class)) %>% 
  dplyr::select(FeatureID = ASV_ID, annot = Class)

algae_tax <- read_csv('data/processed/algae_18s_taxonomy.csv') %>% 
  mutate(Class = ifelse(is.na(Class), 
                        glue::glue('Undetermined class of {Phylum}'), 
                        Class)) %>% 
  dplyr::select(FeatureID = ASV_ID, annot = Class)

# Filtering data ----

fticr_water_filt <- fticr_water %>% 
  column_to_rownames(var = 'Molecular_Formula') %>% 
  filter_data(., min_count = 10)

fticr_sediment_filt <- fticr_sediment %>% 
  column_to_rownames(var = 'Molecular_Formula') %>% 
  filter_data(., min_count = 10)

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

# Calculating NMDS ----

# set.seed(1254)

fticr_water_nmds <- calculate_nmds(fticr_water_norm, distance = 'bray')
fticr_sediment_nmds <- calculate_nmds(fticr_sediment_norm, distance = 'bray')

micro_water_nmds <- calculate_nmds(micro_water_norm, distance = 'bray')
micro_sediment_nmds <- calculate_nmds(micro_sediment_norm, distance = 'bray')

algae_water_nmds <- calculate_nmds(algae_water_norm, distance = 'bray')
algae_sediment_nmds <- calculate_nmds(algae_sediment_norm, distance = 'bray')

# Calculating PERMANOVA

metadata_water_perm <- metadata_water %>% 
  column_to_rownames(var = 'SampleID') %>% 
  select(Temperature, Phytoplankton_biovolume = phyto, urbanization, days_passed)

metadata_sediment_perm <- metadata_sediment %>% 
  column_to_rownames(var = 'SampleID') %>% 
  select(Temperature, Phytoplankton_biovolume = phyto, urbanization, days_passed)

formula <- 'data ~ Temperature + urbanization + Phytoplankton_biovolume + days_passed'

# set.seed(985)
fticr_water_permanova <- calculate_permanova(fticr_water_norm,
                                             metadata_water_perm[rownames(fticr_water_norm),],
                                             distance = 'bray',
                                             formula = formula)

fticr_sediment_permanova <- calculate_permanova(fticr_sediment_norm,
                                                metadata_sediment_perm[rownames(fticr_sediment_norm),],
                                                distance = 'bray',
                                                formula = formula)


micro_water_permanova <- calculate_permanova(micro_water_norm,
                                             metadata_water_perm[rownames(micro_water_norm),],
                                             distance = 'bray',
                                             formula = formula)


micro_sediment_permanova <- calculate_permanova(micro_sediment_norm,
                                                metadata_sediment_perm[rownames(micro_sediment_norm),],
                                                distance = 'bray',
                                                formula = formula)


algae_water_permanova <- calculate_permanova(algae_water_norm,
                                             metadata_water_perm[rownames(algae_water_norm),],
                                             distance = 'bray',
                                             formula = formula)


algae_sediment_permanova <- calculate_permanova(algae_sediment_norm,
                                                metadata_sediment_perm[rownames(algae_sediment_norm),],
                                                distance = 'bray',
                                                formula = formula)

fticr_water_permanova %>% 
  rownames_to_column(var = 'var') %>% 
  write_csv('outputs/tables/permanova_fticr_water.csv')

fticr_sediment_permanova %>% 
  rownames_to_column(var = 'var') %>% 
  write_csv('outputs/tables/permanova_fticr_sediment.csv')

micro_water_permanova %>% 
  rownames_to_column(var = 'var') %>% 
  write_csv('outputs/tables/permanova_micro_water.csv')

micro_sediment_permanova %>% 
  rownames_to_column(var = 'var') %>% 
  write_csv('outputs/tables/permanova_micro_sediment.csv')

algae_water_permanova %>% 
  rownames_to_column(var = 'var') %>% 
  write_csv('outputs/tables/permanova_algae_water.csv')

algae_sediment_permanova %>% 
  rownames_to_column(var = 'var') %>% 
  write_csv('outputs/tables/permanova_algae_sediment.csv')

# Plotting NMDS ----

## FTICR ----

### Water ----

metadata_water_ready <- metadata_water %>% 
  column_to_rownames(var = 'SampleID') %>% 
  select(Temperature, Phytoplankton_biovolume = phyto, TOC, TN, pH, Turbidity,
         Precipitation, Na, Fe, P, Mg, land_use_perc) %>% 
  decostand(method = 'standardize')

metadata_sediment_ready <- metadata_sediment %>% 
  column_to_rownames(var = 'SampleID') %>% 
  select(Temperature, Phytoplankton_biovolume = phyto, Precipitation, 
         land_use_perc, NH4, NO3, P, water_content = GWC_percent) %>% 
  decostand(method = 'standardize')

fticr_water_envfit <- envfit(fticr_water_nmds, 
                             metadata_water_ready[rownames(fticr_water_norm),],
                             perm = 999)

fticr_water_arrows <- scores(fticr_water_envfit, 'vectors') %>% 
  as.data.frame() %>% 
  rownames_to_column(var = 'Variable') %>% 
  add_column(pval = fticr_water_envfit$vectors$pvals) %>% 
  mutate(significance = ifelse(pval < 0.05, 'sig', 'nosig'))

fticr_water_arrows %>% write_csv('outputs/tables/envfit_fticr_water.csv')

fticr_water_nmds_plot <- scores(fticr_water_nmds) %>% 
  as.data.frame() %>% 
  rownames_to_column(var = 'SampleID') %>% 
  left_join(metadata_water) %>% 
  ggplot() +
  geom_hline(yintercept = 0,
             linetype = 2) +
  geom_vline(xintercept = 0,
             linetype = 2) +
  geom_star(aes(x = NMDS1,
                y = NMDS2,
                fill = urbanization,
                starshape = Site),
            starstroke = .2,
            size = 2.5) +
  geom_segment(data = fticr_water_arrows,
               aes(x = 0,
                   y = 0,
                   xend = NMDS1 * .55,
                   yend = NMDS2 * .55,
                   color = significance),
               arrow = arrow(length = unit(0.5, 'lines')),
               show.legend = FALSE) +
  geom_text(data = fticr_water_arrows,
            aes(x = NMDS1 * .6,
                y = NMDS2 * .6,
                label = Variable,
                color = significance),
            size = 2,
            show.legend = FALSE) +
  labs(title = 'Water',
       fill = 'Perc. urbanization') +
  scale_fill_manual(values = c("#880E4F", "#558B2F", "#F57F17")) +
  scale_starshape_manual(values = c(1, 2, 14, 9, 28, 13)) +
  scale_color_manual(values = c('sig' = 'red', 'nosig' = 'black')) +
  guides(starshape = guide_legend(override.aes = list(size = 3), nrow = 1),
         fill = guide_legend(nrow = 1)) +
  theme_bw() +
  theme(panel.grid = element_blank(),
        plot.title = element_text(face = 'bold', hjust = 0.5),
        legend.position = 'bottom')

fticr_water_nmds_plot

### Sediment ----
fticr_sediment_envfit <- envfit(fticr_sediment_nmds, 
                                metadata_sediment_ready[rownames(fticr_sediment_norm),],
                                perm = 999)

fticr_sediment_arrows <- scores(fticr_sediment_envfit, 'vectors') %>% 
  as.data.frame() %>% 
  rownames_to_column(var = 'Variable')  %>% 
  add_column(pval = fticr_sediment_envfit$vectors$pvals) %>% 
  mutate(significance = ifelse(pval < 0.05, 'sig', 'nosig'))

fticr_sediment_arrows %>% write_csv('outputs/tables/envfit_fticr_sediment.csv')

fticr_sediment_nmds_plot <- scores(fticr_sediment_nmds) %>% 
  as.data.frame() %>% 
  rownames_to_column(var = 'SampleID') %>% 
  left_join(metadata_sediment) %>% 
  ggplot() +
  geom_hline(yintercept = 0,
             linetype = 2) +
  geom_vline(xintercept = 0,
             linetype = 2) +
  geom_star(aes(x = NMDS1,
                y = NMDS2,
                fill = urbanization,
                starshape = Site),
            starstroke = .2,
            size = 2.5) +
  geom_segment(data = fticr_sediment_arrows,
               aes(x = 0,
                   y = 0,
                   xend = NMDS1 * .55,
                   yend = NMDS2 * .55,
                   color = significance),
               arrow = arrow(length = unit(0.5, 'lines')),
               show.legend = FALSE) +
  geom_text(data = fticr_sediment_arrows,
            aes(x = NMDS1 * .6,
                y = NMDS2 * .6,
                label = Variable,
                color = significance),
            size = 2,
            show.legend = FALSE) +
  labs(title = 'Sediment',
       fill = 'Perc. urbanization') +
  scale_fill_manual(values = c("#880E4F", "#558B2F", "#F57F17")) +
  scale_starshape_manual(values = c(1, 2, 14, 9, 28, 13)) +
  scale_color_manual(values = c('sig' = 'red', 'nosig' = 'black')) +
  guides(starshape = guide_legend(override.aes = list(size = 3), nrow = 1),
         fill = guide_legend(nrow = 1)) +
  theme_bw() +
  theme(panel.grid = element_blank(),
        plot.title = element_text(face = 'bold', hjust = 0.5),
        legend.position = 'bottom')

fticr_sediment_nmds_plot

## Bacteria ----

### Water ----
micro_water_envfit <- envfit(micro_water_nmds, 
                             metadata_water_ready[rownames(micro_water_norm),],
                             perm = 999)

micro_water_arrows <- scores(micro_water_envfit, 'vectors') %>% 
  as.data.frame() %>% 
  rownames_to_column(var = 'Variable') %>% 
  add_column(pval = micro_water_envfit$vectors$pvals) %>% 
  mutate(significance = ifelse(pval < 0.05, 'sig', 'nosig'))

micro_water_arrows %>% write_csv('outputs/tables/envfit_micro_water.csv')

micro_water_nmds_plot <- scores(micro_water_nmds) %>% 
  as.data.frame() %>% 
  rownames_to_column(var = 'SampleID') %>% 
  left_join(metadata_water) %>% 
  ggplot() +
  geom_hline(yintercept = 0,
             linetype = 2) +
  geom_vline(xintercept = 0,
             linetype = 2) +
  geom_star(aes(x = NMDS1,
                y = NMDS2,
                fill = urbanization,
                starshape = Site),
            starstroke = .2,
            size = 2.5) +
  geom_segment(data = micro_water_arrows,
               aes(x = 0,
                   y = 0,
                   xend = NMDS1 * 3,
                   yend = NMDS2 * 3,
                   color = significance),
               arrow = arrow(length = unit(0.5, 'lines')),
               show.legend = FALSE) +
  geom_text(data = micro_water_arrows,
            aes(x = NMDS1 * 3.2,
                y = NMDS2 * 3.2,
                label = Variable,
                color = significance),
            size = 2,
            show.legend = FALSE) +
  labs(title = 'Water',
       fill = 'Perc. urbanization') +
  scale_fill_manual(values = c("#880E4F", "#558B2F", "#F57F17")) +
  scale_starshape_manual(values = c(1, 2, 14, 9, 28, 13)) +
  scale_color_manual(values = c('sig' = 'red', 'nosig' = 'black')) +
  guides(starshape = guide_legend(override.aes = list(size = 3), nrow = 1),
         fill = guide_legend(nrow = 1)) + 
  theme_bw() +
  theme(panel.grid = element_blank(),
        plot.title = element_text(face = 'bold', hjust = 0.5),
        legend.position = 'bottom')

micro_water_nmds_plot

### Sediment ----
micro_sediment_envfit <- envfit(micro_sediment_nmds, 
                                metadata_sediment_ready[rownames(micro_sediment_norm),],
                                perm = 999)

micro_sediment_arrows <- scores(micro_sediment_envfit, 'vectors') %>% 
  as.data.frame() %>% 
  rownames_to_column(var = 'Variable') %>% 
  add_column(pval = micro_sediment_envfit$vectors$pvals) %>% 
  mutate(significance = ifelse(pval < 0.05, 'sig', 'nosig'))

micro_sediment_arrows %>% write_csv('outputs/tables/envfit_micro_sediment.csv')

micro_sediment_nmds_plot <- scores(micro_sediment_nmds) %>% 
  as.data.frame() %>% 
  rownames_to_column(var = 'SampleID') %>% 
  left_join(metadata_sediment) %>% 
  ggplot() +
  geom_hline(yintercept = 0,
             linetype = 2) +
  geom_vline(xintercept = 0,
             linetype = 2) +
  geom_star(aes(x = NMDS1,
                y = NMDS2,
                fill = urbanization,
                starshape = Site),
            starstroke = .2,
            size = 2.5) +
  geom_segment(data = micro_sediment_arrows,
               aes(x = 0,
                   y = 0,
                   xend = NMDS1 * 3,
                   yend = NMDS2 * 3,
                   color = significance),
               arrow = arrow(length = unit(0.5, 'lines')),
               show.legend = FALSE) +
  geom_text(data = micro_sediment_arrows,
            aes(x = NMDS1 * 3.2,
                y = NMDS2 * 3.2,
                label = Variable,
                color = significance),
            size = 2,
            show.legend = FALSE) +
  labs(title = 'Sediment',
       fill = 'Perc. urbanization') +
  scale_fill_manual(values = c("#880E4F", "#558B2F", "#F57F17")) +
  scale_starshape_manual(values = c(1, 2, 14, 9, 28, 13)) +
  scale_color_manual(values = c('sig' = 'red', 'nosig' = 'black')) +
  guides(starshape = guide_legend(override.aes = list(size = 3), nrow = 1),
         fill = guide_legend(nrow = 1)) + 
  theme_bw() +
  theme(panel.grid = element_blank(),
        plot.title = element_text(face = 'bold', hjust = 0.5),
        legend.position = 'bottom')

micro_sediment_nmds_plot

## Algae ----

### Water ----
algae_water_envfit <- envfit(algae_water_nmds, 
                             metadata_water_ready[rownames(algae_water_norm),],
                             perm = 999)

algae_water_arrows <- scores(algae_water_envfit, 'vectors') %>% 
  as.data.frame() %>% 
  rownames_to_column(var = 'Variable') %>% 
  add_column(pval = algae_water_envfit$vectors$pvals) %>% 
  mutate(significance = ifelse(pval < 0.05, 'sig', 'nosig'))

algae_water_arrows %>% write_csv('outputs/tables/envfit_algae_water.csv')

algae_water_nmds_plot <- scores(algae_water_nmds) %>% 
  as.data.frame() %>% 
  rownames_to_column(var = 'SampleID') %>% 
  left_join(metadata_water) %>% 
  ggplot() +
  geom_hline(yintercept = 0,
             linetype = 2) +
  geom_vline(xintercept = 0,
             linetype = 2) +
  geom_star(aes(x = NMDS1,
                y = NMDS2,
                fill = urbanization,
                starshape = Site),
            starstroke = .2,
            size = 2.5) +
  geom_segment(data = algae_water_arrows,
               aes(x = 0,
                   y = 0,
                   xend = NMDS1 * 1.8,
                   yend = NMDS2 * 1.8,
                   color = significance),
               arrow = arrow(length = unit(0.5, 'lines')),
               show.legend = FALSE) +
  geom_text(data = algae_water_arrows,
            aes(x = NMDS1 * 1.9,
                y = NMDS2 * 1.9,
                label = Variable,
                color = significance),
            size = 2,
            show.legend = FALSE) +
  labs(title = 'Water',
       fill = 'Perc. urbanization') +
  scale_fill_manual(values = c("#880E4F", "#558B2F", "#F57F17")) +
  scale_starshape_manual(values = c(1, 2, 14, 9, 28, 13)) +
  scale_color_manual(values = c('sig' = 'red', 'nosig' = 'black')) +
  guides(starshape = guide_legend(override.aes = list(size = 3), nrow = 1),
         fill = guide_legend(nrow = 1)) + 
  theme_bw() +
  theme(panel.grid = element_blank(),
        plot.title = element_text(face = 'bold', hjust = 0.5),
        legend.position = 'bottom')

algae_water_nmds_plot

### Sediment ----
algae_sediment_envfit <- envfit(algae_sediment_nmds, 
                                metadata_sediment_ready[rownames(algae_sediment_norm),],
                                perm = 999)

algae_sediment_arrows <- scores(algae_sediment_envfit, 'vectors') %>% 
  as.data.frame() %>% 
  rownames_to_column(var = 'Variable') %>% 
  add_column(pval = algae_sediment_envfit$vectors$pvals) %>% 
  mutate(significance = ifelse(pval < 0.05, 'sig', 'nosig'))

algae_sediment_arrows %>% write_csv('outputs/tables/envfit_algae_sediment.csv')

algae_sediment_nmds_plot <- scores(algae_sediment_nmds) %>% 
  as.data.frame() %>% 
  rownames_to_column(var = 'SampleID') %>% 
  left_join(metadata_sediment) %>% 
  ggplot() +
  geom_hline(yintercept = 0,
             linetype = 2) +
  geom_vline(xintercept = 0,
             linetype = 2) +
  geom_star(aes(x = NMDS1,
                y = NMDS2,
                fill = urbanization,
                starshape = Site),
            starstroke = .2,
            size = 2.5) +
  geom_segment(data = algae_sediment_arrows,
               aes(x = 0,
                   y = 0,
                   xend = NMDS1 * 1.8,
                   yend = NMDS2 * 1.8,
                   color = significance),
               arrow = arrow(length = unit(0.5, 'lines')),
               show.legend = FALSE) +
  geom_text(data = algae_sediment_arrows,
            aes(x = NMDS1 * 1.9,
                y = NMDS2 * 1.9,
                label = Variable,
                color = significance),
            size = 2,
            show.legend = FALSE) +
  labs(title = 'Sediment',
       fill = 'Perc. urbanization') +
  scale_fill_manual(values = c("#880E4F", "#558B2F", "#F57F17")) +
  scale_starshape_manual(values = c(1, 2, 14, 9, 28, 13)) +
  scale_color_manual(values = c('sig' = 'red', 'nosig' = 'black')) +
  guides(starshape = guide_legend(override.aes = list(size = 3), nrow = 1),
         fill = guide_legend(nrow = 1)) + 
  theme_bw() +
  theme(panel.grid = element_blank(),
        plot.title = element_text(face = 'bold', hjust = 0.5),
        legend.position = 'bottom')

algae_sediment_nmds_plot

# Taxonomic profiles ----

# Adding tax/annotation identification ----

fticr_water_annot <- fticr_water_norm %>% 
  as.data.frame() %>% 
  rownames_to_column(var = 'SampleID') %>% 
  pivot_longer(!SampleID, names_to = 'FeatureID', values_to = 'rel_abundance') %>% 
  left_join(fticr_annot, by = 'FeatureID') %>% 
  group_by(SampleID, annot) %>% 
  summarise(rel_abundance = sum(rel_abundance)) %>% 
  left_join(metadata_water) %>% 
  mutate(sample_type = 'Water')

fticr_sediment_annot <- fticr_sediment_norm %>% 
  as.data.frame() %>% 
  rownames_to_column(var = 'SampleID') %>% 
  pivot_longer(!SampleID, names_to = 'FeatureID', values_to = 'rel_abundance') %>% 
  left_join(fticr_annot, by = 'FeatureID') %>% 
  group_by(SampleID, annot) %>% 
  summarise(rel_abundance = sum(rel_abundance)) %>% 
  left_join(metadata_sediment) %>% 
  mutate(sample_type = 'Sediment')

fticr_annot_plot <- plyr::rbind.fill(fticr_water_annot, fticr_sediment_annot) %>% 
  mutate(sample_type = factor(sample_type, levels = c('Water', 'Sediment'))) %>% 
  ggplot() +
  geom_col(aes(x = SampleID,
               y = rel_abundance,
               fill = annot)) +
  scale_y_continuous(labels = scales::percent) +
  scale_fill_manual(values = ggpubr::get_palette('Dark2', 9)) +
  facet_grid2(cols = vars(sample_type, Site),
              scales = 'free_x',
              strip = strip_nested(
                background_x = elem_list_rect(
                  color = rep('transparent', 14),
                  fill = c('steelblue', 'orange3', rep('transparent', 12))
                )
              )) +
  labs(y = 'Relative abundance',
       fill = 'Molecular class') +
  guides(fill = guide_legend(nrow = 2)) +
  theme_bw() +
  theme(panel.grid = element_blank(),
        axis.text.x = element_blank(),
        axis.text.y = element_text(size = 6),
        axis.title.y = element_text(size = 7),
        axis.title.x = element_blank(),
        strip.text.x = element_text(size = 7),
        legend.position = 'bottom',
        legend.key.spacing = unit(0.5, 'lines'),
        plot.title = element_text(size = 7, face = 'bold', hjust = 0.5),
        legend.title = element_text(size = 7),
        legend.text = element_text(size = 6),
        legend.title.position = 'top',
        legend.key.size = unit(0.5, 'lines'))

fticr_annot_plot

micro_water_tax <- micro_water_norm %>% 
  as.data.frame() %>% 
  rownames_to_column(var = 'SampleID') %>% 
  pivot_longer(!SampleID, names_to = 'FeatureID', values_to = 'rel_abundance') %>% 
  filter(rel_abundance > 0) %>% 
  left_join(micro_tax, by = 'FeatureID') %>% 
  group_by(SampleID, annot) %>% 
  summarise(rel_abundance = sum(rel_abundance)) %>% 
  left_join(metadata_water) %>% 
  mutate(sample_type = 'Water')

micro_sediment_tax <- micro_sediment_norm %>% 
  as.data.frame() %>% 
  rownames_to_column(var = 'SampleID') %>% 
  pivot_longer(!SampleID, names_to = 'FeatureID', values_to = 'rel_abundance') %>% 
  filter(rel_abundance > 0) %>% 
  left_join(micro_tax, by = 'FeatureID') %>% 
  group_by(SampleID, annot) %>% 
  summarise(rel_abundance = sum(rel_abundance)) %>% 
  left_join(metadata_sediment) %>% 
  mutate(sample_type = 'Sediment')

micro_tax_plot <- plyr::rbind.fill(micro_water_tax, micro_sediment_tax) %>% 
  mutate(sample_type = factor(sample_type, levels = c('Water', 'Sediment'))) %>% 
  ungroup() %>% 
  mutate(annot = fct_lump_n(annot, n = 10, w = rel_abundance)) %>% 
  ggplot() +
  geom_col(aes(x = SampleID,
               y = rel_abundance,
               fill = annot)) +
  scale_y_continuous(labels = scales::percent) +
  scale_fill_manual(values = c(ggpubr::get_palette('Paired', 10), 'gray50')) +
  facet_grid2(cols = vars(sample_type, Site),
              scales = 'free_x',
              strip = strip_nested(
                background_x = elem_list_rect(
                  color = rep('transparent', 14),
                  fill = c('steelblue', 'orange3', rep('transparent', 12))
                )
              )) +
  labs(y = 'Relative abundance',
       fill = 'Class') +
  guides(fill = guide_legend(nrow = 2)) +
  theme_bw() +
  theme(panel.grid = element_blank(),
        axis.text.x = element_blank(),
        axis.text.y = element_text(size = 6),
        axis.title.y = element_text(size = 7),
        axis.title.x = element_blank(),
        strip.text.x = element_text(size = 7),
        legend.position = 'bottom',
        legend.key.spacing = unit(0.5, 'lines'),
        plot.title = element_text(size = 7, face = 'bold', hjust = 0.5),
        legend.title = element_text(size = 7),
        legend.text = element_text(size = 6),
        legend.title.position = 'top',
        legend.key.size = unit(0.5, 'lines'))

micro_tax_plot

algae_water_tax <- algae_water_norm %>% 
  as.data.frame() %>% 
  rownames_to_column(var = 'SampleID') %>% 
  pivot_longer(!SampleID, names_to = 'FeatureID', values_to = 'rel_abundance') %>% 
  left_join(algae_tax, by = 'FeatureID') %>% 
  group_by(SampleID, annot) %>% 
  summarise(rel_abundance = sum(rel_abundance)) %>% 
  left_join(metadata_water) %>% 
  mutate(sample_type = 'Water')

algae_sediment_tax <- algae_sediment_norm %>% 
  as.data.frame() %>% 
  rownames_to_column(var = 'SampleID') %>% 
  pivot_longer(!SampleID, names_to = 'FeatureID', values_to = 'rel_abundance') %>% 
  left_join(algae_tax, by = 'FeatureID') %>% 
  group_by(SampleID, annot) %>% 
  summarise(rel_abundance = sum(rel_abundance)) %>% 
  left_join(metadata_sediment) %>% 
  mutate(sample_type = 'Sediment')

algae_tax_plot <- plyr::rbind.fill(algae_water_tax, algae_sediment_tax) %>% 
  mutate(sample_type = factor(sample_type, levels = c('Water', 'Sediment'))) %>% 
  ungroup() %>% 
  mutate(annot = ifelse(is.na(annot), 'Undetermined', annot),
         annot = fct_lump_n(annot, n = 9, w = rel_abundance)) %>% 
  ggplot() +
  geom_col(aes(x = SampleID,
               y = rel_abundance,
               fill = annot)) +
  scale_y_continuous(labels = scales::percent) +
  scale_fill_manual(values = ggpubr::get_palette('Set1', 10)) +
  facet_grid2(cols = vars(sample_type, Site),
              scales = 'free_x',
              strip = strip_nested(
                background_x = elem_list_rect(
                  color = rep('transparent', 14),
                  fill = c('steelblue', 'orange3', rep('transparent', 12))
                )
              )) +
  labs(y = 'Relative abundance',
       fill = 'Class') +
  guides(fill = guide_legend(nrow = 2)) +
  theme_bw() +
  theme(panel.grid = element_blank(),
        axis.text.x = element_blank(),
        axis.text.y = element_text(size = 6),
        axis.title.y = element_text(size = 7),
        axis.title.x = element_blank(),
        strip.text.x = element_text(size = 7),
        legend.position = 'bottom',
        legend.key.spacing = unit(0.5, 'lines'),
        plot.title = element_text(size = 7, face = 'bold', hjust = 0.5),
        legend.title = element_text(size = 7),
        legend.text = element_text(size = 6),
        legend.title.position = 'top',
        legend.key.size = unit(0.5, 'lines'))

algae_tax_plot

# Finalizing plots ----

lay <- "
AA
BB
"

fticr_final <- fticr_annot_plot + ((fticr_water_nmds_plot + fticr_sediment_nmds_plot) + 
                                     plot_layout(guides = 'collect')) +
  plot_layout(design = lay) +
  plot_annotation(tag_levels = 'A') &
  theme(axis.text = element_text(size = 6),
        axis.title = element_text(size = 7),
        legend.position = 'bottom',
        legend.key.spacing = unit(0.5, 'lines'),
        plot.title = element_text(size = 8),
        legend.title = element_text(size = 7),
        legend.text = element_text(size = 6),
        legend.title.position = 'top',
        legend.key.size = unit(0.5, 'lines'))

fticr_final

ggsave('outputs/figures_final/figure_3.png', fticr_final, 
       dpi = 300,
       units = 'mm',
       width = 180, 
       height = 180)

micro_final <- micro_tax_plot + ((micro_water_nmds_plot + micro_sediment_nmds_plot) + 
                                   plot_layout(guides = 'collect')) +
  plot_layout(design = lay) +
  plot_annotation(tag_levels = 'A') &
  theme(axis.text = element_text(size = 6),
        axis.title = element_text(size = 7),
        legend.position = 'bottom',
        legend.key.spacing = unit(0.5, 'lines'),
        plot.title = element_text(size = 8),
        legend.title = element_text(size = 7),
        legend.text = element_text(size = 6),
        legend.title.position = 'top',
        legend.key.size = unit(0.5, 'lines'))

micro_final

ggsave('outputs/figures_final/figure_4.png', micro_final, 
       dpi = 300,
       units = 'mm',
       width = 180, 
       height = 180)

algae_final <- algae_tax_plot + ((algae_water_nmds_plot + algae_sediment_nmds_plot) + 
                                   plot_layout(guides = 'collect')) +
  plot_layout(design = lay) +
  plot_annotation(tag_levels = 'A') &
  theme(axis.text = element_text(size = 6),
        axis.title = element_text(size = 7),
        legend.position = 'bottom',
        legend.key.spacing = unit(0.5, 'lines'),
        plot.title = element_text(size = 8),
        legend.title = element_text(size = 7),
        legend.text = element_text(size = 6),
        legend.title.position = 'top',
        legend.key.size = unit(0.5, 'lines'))

algae_final

ggsave('outputs/figures_final/figure_5.png', algae_final, 
       dpi = 300,
       units = 'mm',
       width = 180, 
       height = 180)


