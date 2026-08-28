library(vegan)
library(mixOmics)
library(ggstar)
library(ggh4x)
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
         Site = factor(Site, levels = c('PO', 'AL', 'NO', 'KI', 'BA', 'MI')))

metadata_sediment <- read_csv('data/processed/metadata_sediment_imputted.csv') %>% 
  mutate(urbanization = factor(urbanization, 
                               levels = c('Low (< 20%)', 'Medium (20% - 50%)',
                                          'High (> 50%)')),
         phyto_bin = factor(phyto_bin, levels = c('Low phyto', 'Medium phyto',
                                                  'High phyto')),
         Site = factor(Site, levels = c('PO', 'AL', 'NO', 'KI', 'BA', 'MI')))

# fticr_annot <- read_csv('data/processed/fticr_peak_annotation.csv') 

fticr_water <- read_csv('data/processed/fticr_water_features.csv') 

fticr_sediment <- read_csv('data/processed/fticr_sediment_features.csv')

micro_water <- read_csv('data/processed/asv_16s_water_features.csv')
micro_sediment <- read_csv('data/processed/asv_16s_sediment_features.csv')

algae_water <- read_csv('data/processed/algae_18s_water_features.csv')
algae_sediment <- read_csv('data/processed/algae_18s_sediment_features.csv')

# Water ----

## Mixomics ----

# Getting data for mixomics

water_for_mixomics <- prepare_for_mixomics(fticr_water,
                                           micro_water,
                                           algae_water,
                                           metadata_water,
                                           perc_fil = .8,
                                           group_col = 'phyto_bin')

r1 <- pls(water_for_mixomics$X$micro, water_for_mixomics$X$algae, ncomp = 1)
cor(r1$variates$X, r1$variates$Y)
# Preparing design matrix

des_mat <- matrix(0.9, ncol = length(water_for_mixomics$X), 
                  nrow = length(water_for_mixomics$X), 
                  dimnames = list(names(water_for_mixomics$X), names(water_for_mixomics$X)))

diag(des_mat) <- 0

# Running mixomics

diablo_water_init <- block.plsda(water_for_mixomics$X, 
                                 water_for_mixomics$Y, 
                                 ncomp = 5, 
                                 design = des_mat)

perf_water_init <- perf(diablo_water_init,
                        validation = 'loo',
                        nrepeat = 5)

plot(perf_water_init)

perf_water_init$choice.ncomp$WeightedVote

# ncomp <- perf_water_init$choice.ncomp$WeightedVote["Overall.BER", "mahalanobis.dist"]

ncomp <- 2

# set.seed(123) # for reproducibility
test.keepX <- list(fticr = seq(100, 500, 25),
                   micro = seq(20, 100, 20),
                   algae = seq(20, 50, 10))

tune_water <- tune.block.splsda(water_for_mixomics$X, 
                                water_for_mixomics$Y,  
                                ncomp = 2, 
                                test.keepX = test.keepX, 
                                design = des_mat,
                                validation = 'loo', 
                                nrepeat = 1,
                                # near.zero.var = TRUE,
                                BPPARAM = BiocParallel::SnowParam(workers = 12),
                                dist = "centroids.dist")

tune_water$choice.keepX

# save.image('mixomics.RData')

# $fticr
# [1] 350 350
# 
# $micro
# [1] 40 20
# 
# $algae
# [1] 20 20

water_keepX <- list(fticr = c(350, 350),
                    micro = c(40, 20),
                    algae = c(20, 20))

diablo_water_final <- block.splsda(water_for_mixomics$X,
                                   water_for_mixomics$Y,
                                   ncomp = 2,
                                   keepX = water_keepX,
                                   design = des_mat)

water_diablo_scores <- plotIndiv(diablo_water_final,
                                 block = 'weighted.average',
                                 comp = c(1, 2))

perf_water_final <- perf(diablo_water_final,
                         validation = 'loo',
                         nrepeat = 10,
                         dist = 'centroids.dist')

plot(perf_water_final)

auroc_water <- auroc(diablo_water_final, roc.block = 'micro', roc.comp = 2,
      plot = TRUE)


water_diablo_plot <- water_diablo_scores$df %>% 
  rownames_to_column(var = 'SampleID') %>% 
  left_join(metadata_water) %>% 
  ggplot(aes(x = x,
             y = y)) +
  geom_star(aes(fill = phyto_bin,
                starshape = Site),
            size = 3,
            starstroke = 0.5) +
  scale_fill_brewer(palette = 'Dark2') +
  scale_starshape_manual(values = c(1, 2, 14, 9, 28, 13)) +
  labs(x = 'Variate1',
       y = 'Variate2') +
  theme_bw() +
  theme(panel.grid = element_blank(),
        axis.text = element_text(size = 5),
        axis.title = element_text(size = 6),
        legend.text = element_text(size = 5),
        legend.title = element_text(size = 6),
        legend.position = 'bottom',
        legend.key.size = unit(1, 'lines'),
        legend.key.spacing = unit(0.2, 'lines'),
        legend.title.position = 'top')


water_diablo_plot

X_df <- water_for_mixomics$X %>% 
  reduce(cbind) %>% 
  t() %>% 
  as.data.frame() %>% 
  rownames_to_column(var = 'FeatureID') %>% 
  pivot_longer(!FeatureID, names_to = 'SampleID', values_to = 'norm_int')

# Annots 

fticr_annot <- read_csv('data/processed/fticr_peak_annotation.csv') %>% 
  dplyr::select(FeatureID = Molecular_Formula, annot = Class)

micro_tax <- read_csv('data/processed/asv_16s_taxonomy.csv') %>% 
  dplyr::select(FeatureID = ASV_ID, annot = Class)

algae_tax <- read_csv('data/processed/algae_18s_taxonomy.csv') %>% 
  dplyr::select(FeatureID = ASV_ID, annot = Class)

annot_feature <- rbind(fticr_annot, micro_tax, algae_tax)

water_diablo_loadings <- plotLoadings(diablo_water_final, comp = 1, contrib = 'max', method = 'median') %>% 
  reduce(rbind) %>% 
  rownames_to_column(var = 'FeatureID') %>% 
  inner_join(X_df) %>% 
  left_join(metadata_water) %>% 
  mutate(dataset = case_when(str_detect(FeatureID, 'ASV') ~ '16S',
                             str_detect(FeatureID, '18S') ~ '18S algae',
                             TRUE ~ 'FTICR')) %>% 
  left_join(annot_feature)

water_diablo_htmp <- water_diablo_loadings %>% 
  group_by(FeatureID, Site) %>% 
  mutate(zscore = (norm_int - mean(norm_int))/ sd(norm_int)) %>% 
  ggplot(aes(x = SampleID,
             y = fct_reorder(FeatureID, importance))) +
  geom_tile(aes(fill = zscore),
            color = 'white',
            linewidth = .1) +
  scale_fill_distiller(palette = 'RdBu', direction = -1, na.value = 'white',
                       limits = c(-2.1, 2.1)) +
  facet_grid2(rows = vars(dataset, annot),
              cols = vars(Site),
              scales = 'free',
              space = 'free',
              strip = strip_nested(
                text_y = element_blank(),
                background_y = element_blank(),
                text_x = element_text(size = 6)
              )) +
  theme_bw() +
  theme(axis.text.x = element_text(angle = 45, hjust = 1, size = 5),
        axis.title = element_blank(),
        axis.text.y = element_blank(),
        legend.text = element_text(size = 5),
        legend.title = element_text(size = 6),
        panel.spacing = unit(0.1, 'lines'),
        axis.ticks.y = element_blank(),
        legend.position = 'bottom',
        legend.key.size = unit(0.5, 'lines'),
        legend.title.position = 'top')

water_diablo_htmp

water_diablo_loadings %>% 
  group_by(FeatureID, Site) %>% 
  mutate(zscore = (norm_int - mean(norm_int))/ sd(norm_int)) %>% 
  ungroup() %>% 
  dplyr::select(dataset, Site, phyto_bin, Date, FeatureID, zscore) %>% 
  arrange(dataset, FeatureID, Site, Date) %>% 
  write_csv('diablo_phyto_feature_abundance.csv')

water_diablo_loadings %>% 
  ungroup() %>% 
  dplyr::select(dataset, FeatureID, importance, annot) %>% 
  distinct() %>% 
  write_csv('diablo_phyto_feature_loadings.csv')

water_diablo_loadings %>% 
  dplyr::select(FeatureID, dataset) %>% 
  distinct() %>% 
  group_by(dataset) %>% 
  count()

water_diablo_loadings %>% 
  dplyr::select(Site, SampleID, phyto, phyto_bin) %>% 
  distinct() %>% 
  ggplot(aes(x = SampleID,
             y = phyto,
             group = Site)) +
  geom_point(aes(color = phyto_bin)) +
  geom_line() +
  facet_grid(cols = vars(Site),
             scales = 'free_x',
             space = 'free') +
  theme(axis.text.x = element_text(angle = 45, hjust = 1))

water_loadings_plot <- water_diablo_loadings %>% 
  dplyr::select(importance, FeatureID, dataset, annot, GroupContrib) %>% 
  distinct() %>% 
  ggplot(aes(x = importance,
             y = fct_reorder(FeatureID, importance))) +
  geom_col(aes(color = GroupContrib,
               fill = GroupContrib),
           show.legend = FALSE,
           color = 'white',
           linewidth = .1) +
  scale_fill_manual(values = c('Low phyto' = "#1B9E77",
                               'Medium phyto' = "#D95F02",
                               'High phyto' = "#7570B3",
                               'Tie' = 'gray')) +
  facet_grid2(rows = vars(dataset, annot),
              scales = 'free',
              space = 'free',
              switch = 'y',
              strip = strip_nested(
                text_y = elem_list_text(angle = c(rep(90, 3), rep(0, 27)),
                                        size = c(rep(6, 3), rep(4, 27))),
                background_y = elem_list_rect(fill = c(rep('gray', 3), rep('transparent', 27)),
                                              color = rep('transparent', 27)),
                size = 'variable',
                clip = 'off'
              )) +
  theme_void() +
  theme(axis.text.x = element_blank(),
        panel.spacing = unit(0.1, 'lines'))

water_loadings_plot

## Titan ----

fticr_bloom_titan <- read_rds('outputs/fticr_bloom_titan.rds')
micro_bloom_titan <- read_rds('outputs/micro_bloom_titan.rds')
algae_bloom_titan <- read_rds('outputs/algae_bloom_titan.rds')

bloom_vals <- metadata_sediment %>% 
  dplyr::select(SampleID, land_use_perc) %>% 
  column_to_rownames(var = 'SampleID')

bloom_titan_res <- list(FTICR = fticr_bloom_titan,
                        `16S` = micro_bloom_titan,
                        `18S algae` = algae_bloom_titan)

all_bloom_titan_res <- imap(bloom_titan_res, function(obj, nm){
  extract_ridges_data(obj) %>% 
    mutate(dataset = nm)
}) %>% reduce(rbind) %>% 
  mutate(direction = ifelse(filter == 1, 'Increaser', 'Decreaser'))

sel_bloom_vars <- all_bloom_titan_res  %>% 
  dplyr::select(id, dataset, direction, z.median) %>% 
  distinct() %>% 
  group_by(dataset, direction) %>% 
  slice_max(n = 20, order_by = z.median)

all_bloom_titan_res %>% 
  dplyr::select(phytoplankton_chk_point = chk_pts,
                maxgrp,
                id, dataset) %>% 
  distinct() %>% 
  left_join(annot_feature, by = c('id' = 'FeatureID')) %>% 
  write_csv('bloom_titan_res.csv')

all_bloom_titan_plot <- all_bloom_titan_res  %>% 
  left_join(annot_feature, by = c('id' = 'FeatureID')) %>% 
  filter(id %in% sel_bloom_vars$id) %>% 
  ggplot(aes(x = chk_pts,
             y = reorder(id, -Q50, median),
             fill = zscore)) +
  ggridges::geom_density_ridges(
    quantile_lines = FALSE, 
    linewidth = 0.25,
    quantiles = 2,
    vline_color = "black", 
    vline_linetype = 2, 
    color = NA,
    alpha = 0.6,
  )  +
  scale_x_continuous(breaks = scales::pretty_breaks(6)) +
  facet_grid2(rows = vars(dataset, direction, annot),
              scales = 'free_y',
              space = 'free',
              switch = 'y',
              strip = strip_nested(size = 'variable',
                                   text_y = elem_list_text(
                                     angle = c(rep(90, 3), rep(0, 100)),
                                     size = c(rep(6, 3), rep(4, 100))
                                   ))) +
  paletteer::scale_fill_paletteer_c("grDevices::Inferno", direction = -1) +
  labs(fill = 'Z-\nscore',
       x = 'Phytoplankton Content') +
  theme_bw() +
  theme(axis.text = element_text(size = 5),
        axis.text.y = element_blank(),
        axis.title = element_text(size = 6),
        axis.title.y = element_blank(),
        axis.ticks.y = element_blank(),
        legend.text = element_text(size = 5),
        legend.title = element_text(size = 6),
        legend.key.size = unit(1, 'lines'),
        legend.key.spacing = unit(0.2, 'lines'),
        legend.key.width = unit(0.5, 'lines'),
        strip.text.y.left = element_text(angle = 0, size = 5),
        strip.placement = 'outer',
        panel.spacing = unit(0.1, 'lines'))

all_bloom_titan_plot 

des <- "
ACD
BCD
"

ggvenn::ggvenn(list(mixo = water_diablo_loadings$FeatureID[water_diablo_loadings$dataset == '18S algae'],
                    titan2 = all_bloom_titan_res$id[all_bloom_titan_res$dataset == '18S algae']))

water_final <- all_bloom_titan_plot + free(water_diablo_plot) + 
  water_loadings_plot + water_diablo_htmp + 
  plot_layout(widths = c(1, .3, 2), heights = c(4, 1), design = des) +
  plot_annotation(tag_levels = list(c('A', 'B', 'C', '')))

# water_final

ggsave('outputs/figures_final/figure_7.png', water_final,
       dpi = 300, units = 'mm', width = 180, height = 180)

# Sediment ----

## Mixomics ----

# Getting data for mixomics

sediment_for_mixomics <- prepare_for_mixomics(fticr_sediment,
                                              micro_sediment,
                                              algae_sediment,
                                              metadata_sediment,
                                              group_col = 'urbanization')


# Preparing design matrix

des_mat <- matrix(0.9, ncol = length(sediment_for_mixomics$X), 
                  nrow = length(sediment_for_mixomics$X), 
                  dimnames = list(names(sediment_for_mixomics$X), names(sediment_for_mixomics$X)))
diag(des_mat) <- 0

# Running mixomics

diablo_sediment_init <- block.plsda(sediment_for_mixomics$X, 
                                    sediment_for_mixomics$Y, 
                                    ncomp = 5, 
                                    design = des_mat)

perf_sediment_init <- perf(diablo_sediment_init,
                           validation = 'loo',
                           nrepeat = 5)

plot(perf_sediment_init)

perf_sediment_init$choice.ncomp$WeightedVote

# ncomp <- perf_sediment_init$choice.ncomp$WeightedVote["Overall.BER", "mahalanobis.dist"]

ncomp <- 3

# set.seed(123) # for reproducibility
test.keepX <- list(fticr = seq(100, 500, 25),
                   micro = seq(20, 100, 20),
                   algae = seq(20, 50, 10))

tune_sediment <- tune.block.splsda(sediment_for_mixomics$X, 
                                   sediment_for_mixomics$Y,  
                                   ncomp = 3, 
                                   test.keepX = test.keepX, 
                                   design = des_mat,
                                   validation = 'loo', 
                                   nrepeat = 1, 
                                   BPPARAM = BiocParallel::SnowParam(workers = 12),
                                   dist = "mahalanobis.dist")

tune_sediment$choice.keepX

# $fticr
# [1] 350 175 125
# 
# $micro
# [1] 20 20 40
# 
# $algae
# [1] 50 50 30

sediment_keepX <- list(fticr = c(350, 175, 125),
                       micro = c(20, 20, 40),
                       algae = c(50, 50, 30))

diablo_sediment_final <- block.splsda(sediment_for_mixomics$X,
                                      sediment_for_mixomics$Y,
                                      ncomp = 3,
                                      keepX = sediment_keepX,
                                      design = des_mat)

sediment_diablo_scores <- plotIndiv(diablo_sediment_final,
                                    blocks = 'weighted.average',
                                    comp = c(1, 2))

perf_sediment_final <- perf(diablo_sediment_final,
                            validation = 'loo',
                            nrepeat = 5)

plot(perf_sediment_final)


sediment_diablo_plot <- sediment_diablo_scores$df %>% 
  rownames_to_column(var = 'SampleID') %>% 
  left_join(metadata_sediment) %>% 
  ggplot(aes(x = x,
             y = y)) +
  geom_star(aes(fill = urbanization,
                starshape = Site),
            size = 3,
            starstroke = 0.5) +
  scale_fill_brewer(palette = 'Set1') +
  scale_starshape_manual(values = c(1, 2, 14, 9, 28, 13)) +
  guides(fill = guide_legend(nrow = 2)) +
  labs(x = 'Variate1',
       y = 'Variate2') +
  theme_bw() +
  theme(panel.grid = element_blank(),
        axis.text = element_text(size = 5),
        axis.title = element_text(size = 6),
        legend.text = element_text(size = 5),
        legend.title = element_text(size = 6),
        legend.position = 'bottom',
        legend.key.size = unit(1, 'lines'),
        legend.key.spacing = unit(0.2, 'lines'),
        legend.title.position = 'top')

sediment_diablo_plot

X_df <- sediment_for_mixomics$X %>% 
  reduce(cbind) %>% 
  t() %>% 
  as.data.frame() %>% 
  rownames_to_column(var = 'FeatureID') %>% 
  pivot_longer(!FeatureID, names_to = 'SampleID', values_to = 'norm_int')

sediment_diablo_loadings <- plotLoadings(diablo_sediment_final, comp = 1, contrib = 'max', method = 'median') %>% 
  reduce(rbind) %>% 
  rownames_to_column(var = 'FeatureID') %>% 
  inner_join(X_df) %>% 
  left_join(metadata_sediment) %>% 
  mutate(dataset = case_when(str_detect(FeatureID, 'ASV') ~ '16S',
                             str_detect(FeatureID, '18S') ~ '18S algae',
                             TRUE ~ 'FTICR')) %>% 
  left_join(annot_feature)

sediment_diablo_htmp <- sediment_diablo_loadings %>% 
  group_by(FeatureID, Site) %>% 
  mutate(zscore = (norm_int - mean(norm_int))/ sd(norm_int)) %>% 
  ggplot(aes(x = SampleID,
             y = fct_reorder(FeatureID, importance))) +
  geom_tile(aes(fill = zscore),
            color = 'white',
            linewidth = 0.1) +
  scale_fill_distiller(palette = 'RdBu', direction = -1, na.value = 'white') +
  facet_grid2(rows = vars(dataset, annot),
              cols = vars(Site),
              scales = 'free',
              space = 'free',
              strip = strip_nested(
                text_y = element_blank(),
                background_y = element_blank(),
                text_x = element_text(size = 6)
              )) +
  theme_bw() +
  theme(axis.text.x = element_text(angle = 45, hjust = 1, size = 5),
        axis.title = element_blank(),
        axis.text.y = element_blank(),
        legend.text = element_text(size = 5),
        legend.title = element_text(size = 6),
        panel.spacing = unit(0.1, 'lines'),
        axis.ticks.y = element_blank(),
        legend.position = 'bottom',
        legend.key.size = unit(0.5, 'lines'),
        legend.title.position = 'top')

sediment_diablo_htmp

sediment_diablo_loadings %>% 
  group_by(FeatureID, Site) %>% 
  mutate(zscore = (norm_int - mean(norm_int))/ sd(norm_int)) %>% 
  ungroup() %>% 
  dplyr::select(dataset, Site, phyto_bin, Date, FeatureID, zscore) %>% 
  arrange(dataset, FeatureID, Site, Date) %>% 
  write_csv('diablo_urb_feature_abundance.csv')

sediment_diablo_loadings %>% 
  ungroup() %>% 
  dplyr::select(dataset, FeatureID, importance, annot) %>% 
  distinct() %>% 
  write_csv('diablo_urb_feature_loadings.csv')

sediment_loadings_plot <- sediment_diablo_loadings %>% 
  dplyr::select(importance, FeatureID, dataset, annot, GroupContrib) %>% 
  distinct() %>% 
  ggplot(aes(x = importance,
             y = fct_reorder(FeatureID, importance))) +
  geom_col(aes(fill = GroupContrib,
               color = GroupContrib),
           show.legend = FALSE,
           color = 'white',
           linewidth = .1) +
  scale_fill_manual(values = c('Low (< 20%)' = "#E41A1C",
                               'Medium (20% - 50%)' = "#377EB8",
                               'High (> 50%)' = "#4DAF4A",
                               tie = 'gray')) +
  facet_grid2(rows = vars(dataset, annot),
              scales = 'free',
              space = 'free',
              switch = 'y',
              strip = strip_nested(
                text_y = elem_list_text(angle = c(rep(90, 3), rep(0, 100)),
                                        size = c(rep(6, 3), rep(4, 100))),
                background_y = elem_list_rect(fill = c(rep('gray', 3), rep('transparent', 100)),
                                              color = rep('transparent', 100)),
                size = 'variable',
                clip = 'off'
              )) +
  theme_void() +
  theme(axis.text.x = element_blank(),
        panel.spacing = unit(0.1, 'lines'),)

sediment_loadings_plot

## Titan ----

fticr_urb_titan <- read_rds('outputs/fticr_urb_titan.rds')
micro_urb_titan <- read_rds('outputs/micro_urb_titan.rds')
algae_urb_titan <- read_rds('outputs/algae_urb_titan.rds')

urb_vals <- metadata_sediment %>% 
  dplyr::select(SampleID, land_use_perc) %>% 
  column_to_rownames(var = 'SampleID')

urb_titan_res <- list(FTICR = fticr_urb_titan,
                      `16S` = micro_urb_titan,
                      `18S algae` = algae_urb_titan)

all_urb_titan_res <- imap(urb_titan_res, function(obj, nm){
  extract_ridges_data(obj) %>% 
    mutate(dataset = nm)
}) %>% reduce(rbind) %>% 
  mutate(direction = ifelse(filter == 1, 'Increaser', 'Decreaser'))

sel_urb_vars <- all_urb_titan_res  %>% 
  dplyr::select(id, dataset, direction, z.median) %>% 
  distinct() %>% 
  group_by(dataset, direction) %>% 
  slice_max(n = 20, order_by = z.median)

all_urb_titan_res %>% 
  dplyr::select(id, dataset, direction, z.median) %>% 
  distinct() %>% 
  left_join(annot_feature, by = c('id' = 'FeatureID')) %>% 
  write_csv('urb_titan_res.csv')

all_urb_titan_plot <- all_urb_titan_res  %>% 
  left_join(annot_feature, by = c('id' = 'FeatureID')) %>% 
  filter(id %in% sel_urb_vars$id) %>% 
  ggplot(aes(x = chk_pts,
             y = reorder(id, -Q50, median),
             fill = zscore)) +
  ggridges::geom_density_ridges(
    quantile_lines = FALSE, 
    linewidth = 0.25,
    quantiles = 2,
    vline_color = "black", 
    vline_linetype = 2, 
    color = NA,
    alpha = 0.6,
  )  +
  scale_x_continuous(breaks = scales::pretty_breaks(6)) +
  facet_grid2(rows = vars(dataset, direction, annot),
              scales = 'free_y',
              space = 'free',
              switch = 'y',
              strip = strip_nested(size = 'variable',
                                   text_y = elem_list_text(
                                     angle = c(rep(90, 3), rep(0, 100)),
                                     size = c(rep(6, 3), rep(4, 100))
                                   ))) +
  paletteer::scale_fill_paletteer_c("grDevices::Inferno", direction = -1) +
  labs(fill = 'Z-\nscore',
       x = 'Urbanization (%)') +
  theme_bw() +
  theme(axis.text = element_text(size = 5),
        axis.text.y = element_blank(),
        axis.title = element_text(size = 6),
        axis.title.y = element_blank(),
        axis.ticks.y = element_blank(),
        legend.text = element_text(size = 5),
        legend.title = element_text(size = 6),
        legend.key.size = unit(1, 'lines'),
        legend.key.spacing = unit(0.2, 'lines'),
        legend.key.width = unit(0.5, 'lines'),
        strip.text.y.left = element_text(angle = 0, size = 5),
        strip.placement = 'outer',
        panel.spacing = unit(0.1, 'lines'))

all_urb_titan_res  %>% 
  left_join(annot_feature, by = c('id' = 'FeatureID')) %>% 
  filter(dataset == '18S algae') %>%  
  ggplot(aes(x = chk_pts,
             y = reorder(id, -Q50, median),
             fill = zscore)) +
  ggridges::geom_density_ridges(
    quantile_lines = FALSE, 
    linewidth = 0.25,
    quantiles = 2,
    vline_color = "black", 
    vline_linetype = 2, 
    color = NA,
    alpha = 0.6,
  )  +
  scale_x_continuous(breaks = scales::pretty_breaks(6)) +
  facet_grid2(rows = vars(dataset, direction, annot),
              scales = 'free_y',
              space = 'free',
              switch = 'y',
              strip = strip_nested(size = 'variable',
                                   text_y = elem_list_text(
                                     angle = c(rep(90, 3), rep(0, 100)),
                                     size = c(rep(8, 3), rep(8, 100))
                                   ))) +
  paletteer::scale_fill_paletteer_c("grDevices::Inferno", direction = -1) +
  labs(fill = 'Z-\nscore',
       x = 'Urbanization (%)') +
  theme_bw() +
  theme(axis.text = element_text(size = 5),
        axis.text.y = element_blank(),
        axis.title = element_text(size = 6),
        axis.title.y = element_blank(),
        axis.ticks.y = element_blank(),
        legend.text = element_text(size = 5),
        legend.title = element_text(size = 6),
        legend.key.size = unit(1, 'lines'),
        legend.key.spacing = unit(0.2, 'lines'),
        legend.key.width = unit(0.5, 'lines'),
        strip.text.y.left = element_text(angle = 0, size = 5),
        strip.placement = 'outer',
        panel.spacing = unit(0.1, 'lines'))

all_urb_titan_plot 

des <- "
ACD
BCD
"

ggvenn::ggvenn(list(mixo = sediment_diablo_loadings$FeatureID[sediment_diablo_loadings$dataset == 'FTICR'],
                    titan2 = all_urb_titan_res$id[all_urb_titan_res$dataset == 'FTICR']))

sediment_final <- all_urb_titan_plot + free(sediment_diablo_plot) + 
  sediment_loadings_plot + sediment_diablo_htmp + 
  plot_layout(widths = c(1, .3, 2), heights = c(4, 1), design = des) +
  plot_annotation(tag_levels = list(c('A', 'B', 'C', '')))

# sediment_final

ggsave('outputs/figures_final/figure_8.png', sediment_final,
       dpi = 300, units = 'mm', width = 180, height = 180)
