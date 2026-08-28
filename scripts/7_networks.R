library(vegan)
library(mixOmics)
library(ggh4x)
library(ggnetwork)
library(igraph)
library(ggClusterNet)
library(patchwork)
library(SpiecEasi)
library(furrr)
library(parallel)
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
  mutate(heteroatom = str_remove_all(Molecular_Formula, 'C\\d+ H\\d+ '),
         class_heteroatom = glue::glue('{Class}_{heteroatom}')) %>% 
  select(Molecular_Formula, class_heteroatom) %>% 
  distinct()

micro_tax <- read_csv('data/processed/asv_16s_taxonomy.csv') %>% 
  mutate(across(everything(), ~ifelse(str_detect(.x, 'Incertae_Sedis'), NA, .x))) %>% 
  filter(!is.na(Phylum)) %>% 
  mutate(Genus_agg = undetermined_genus(Genus, Family, Order, Class, Phylum, Domain))

algae_tax <- read_csv('data/processed/algae_18s_taxonomy.csv') %>% 
  mutate(across(everything(), ~ifelse(str_detect(.x, 'Incertae_Sedis'), NA, .x))) %>% 
  filter(!is.na(Phylum)) %>% 
  mutate(Genus_agg = undetermined_genus(Genus, Family, Order, Class, Phylum, Domain))

fticr_water_ready <- fticr_water %>%
  pivot_longer(!Molecular_Formula, names_to = 'SampleID', values_to = 'value') %>% 
  left_join(fticr_annot) %>% 
  group_by(SampleID, class_heteroatom) %>% 
  summarise(value = sum(value, na.rm = TRUE), .groups = 'drop') %>% 
  filter(value > 0) %>% 
  pivot_wider(names_from = SampleID, values_from = value, values_fill = 0) %>% 
  column_to_rownames(var = 'class_heteroatom')

micro_water_ready <- micro_water %>% 
  pivot_longer(!ASV_ID, names_to = 'SampleID', values_to = 'value') %>% 
  inner_join(micro_tax) %>% 
  group_by(SampleID, Genus_agg) %>% 
  summarise(value = sum(value, na.rm = TRUE), .groups = 'drop') %>% 
  filter(value > 0) %>% 
  pivot_wider(names_from = SampleID, values_from = value, values_fill = 0) %>% 
  column_to_rownames(var = 'Genus_agg')


algae_water_ready <- algae_water %>% 
  pivot_longer(!ASV_ID, names_to = 'SampleID', values_to = 'value') %>% 
  inner_join(algae_tax) %>% 
  group_by(SampleID, Genus_agg) %>% 
  summarise(value = sum(value, na.rm = TRUE), .groups = 'drop') %>% 
  filter(value > 0) %>% 
  pivot_wider(names_from = SampleID, values_from = value, values_fill = 0) %>% 
  column_to_rownames(var = 'Genus_agg')

# Water ----

for_cor <- prepare_for_correlation(fticr = fticr_water_ready, 
                                   micro = micro_water_ready, 
                                   algae = algae_water_ready, 
                                   metadata = metadata_water,
                                   min_count_fticr = 12,
                                   min_count_micro = 3,
                                   min_count_algae = 3,
                                   percentage_filt = c(.9, 0.6, 0),
                                   group_var = 'phyto_bin') 


water_cors_boots <- imap(for_cor, function(x, y){
  print(y)
  
  res_sparcc_boot <- sparccboot(x, R = 100, ncpus = 4)
  
  return(list(cor = res_sparcc_boot,
              vars = colnames(x)))
  
})


water_nets <- imap(water_cors_boots, function(x, nm){

  
  p <- length(x$vars)
  
  # observed correlation matrix from t0
  res_mat <- matrix(0, p, p)
  res_mat[upper.tri(res_mat)] <- x$cor$t0
  res_mat <- res_mat + t(res_mat)
  diag(res_mat) <- 0
  
  # sign-stability relative to t0
  r_obs  <- x$cor$t0
  r_boot <- x$cor$t
  
  stab_thres <- 0.8
  eps <- 1e-6
  
  stab <- sapply(seq_along(r_obs), function(i) {
    ro <- r_obs[i]
    if (abs(ro) <= eps) return(FALSE)
    bi <- r_boot[, i]
    bi <- bi[abs(bi) > eps]             # ignore ~0 bootstrap values
    if (length(bi) == 0) return(FALSE)
    mean(sign(bi) == sign(ro)) >= stab_thres
  })
  
  stab_mat <- matrix(FALSE, p, p)
  stab_mat[upper.tri(stab_mat)] <- stab
  stab_mat <- stab_mat | t(stab_mat)   # keep logical
  diag(stab_mat) <- FALSE
  
  # global null-based magnitude cutoff (heuristic)
  null_cut <- quantile(abs(x$cor$null_av$t), 0.9, na.rm = TRUE)
  
  # adjacency (1/0) for "kept" edges
  adj <- (abs(res_mat) >= null_cut) & stab_mat
  diag(adj) <- FALSE
  
  adj <- 1L * adj
  colnames(adj) <- x$vars
  rownames(adj) <- x$vars
  
  ig.sparcc <- adj2igraph(adj, 
                          rmEmptyNodes = TRUE,
                          vertex.attr = list(name = colnames(x)))
  
})

water_nets_df <- imap(water_nets, function(net, nm){
  
  lay <- layout_with_fr(net)
  
  net_df <- ggnetwork(net, layout = lay) %>% 
    mutate(phyto_bin = nm)
})

water_net_stats <- imap(water_nets, function(net, nm){
  net_properties(net) %>% 
    as.data.frame() %>% 
    rownames_to_column(var = 'parameters') %>% 
    mutate(phyto_bin = nm)
}) %>% reduce(rbind)

water_net_stats_plot <- water_net_stats %>% 
  filter(!parameters %in% c('edge.connectivity', 'num.neg.edges', 'num.pos.edges')) %>% 
  mutate(phyto_bin = factor(phyto_bin, levels = c('Low phyto', 'Medium phyto',
                                                  'High phyto'))) %>% 
  ggplot(aes(x = phyto_bin,
             y = value)) +
  geom_col(aes(fill = phyto_bin),
           color = 'black') +
  scale_fill_brewer(palette = "Dark2") +
  facet_wrap(~parameters,
             scale = 'free_y',
             nrow = 3) +
  theme_bw() +
  theme(panel.grid = element_blank(),
        axis.text.x = element_text(angle = 45, hjust = 1),
        legend.position = 'none',
        axis.title = element_blank(),
        axis.text = element_text(size = 6),
        strip.text = element_text(size = 5),
        legend.text = element_text(size = 5),
        legend.title = element_text(size = 7))

# water_net_stats_plot

df_for_res <- water_net_stats %>% 
  filter(!parameters %in% c('edge.connectivity', 'num.neg.edges', 'num.pos.edges')) %>% 
  mutate(phyto_bin = factor(phyto_bin, levels = c('Low phyto', 'Medium phyto',
                                                  'High phyto'))) %>% 
  pivot_wider(names_from = parameters, values_from = value)

water_net_plots <- reduce(water_nets_df, rbind) %>% 
  mutate(phyto_bin = factor(phyto_bin,
                            levels = levels(metadata_water$phyto_bin)),
         type = case_when(name %in% micro_tax$Genus_agg ~ '16S',
                          name %in% algae_tax$Genus_agg ~ '18S',
                          TRUE ~ 'FTICR-MS')) %>% 
  ggplot(aes(x = x, 
             y = y,
             xend = xend,
             yend = yend)) +
  geom_edges(color = 'black',
             linewidth = 0.3) +
  ggnewscale::new_scale_color() +
  geom_nodes(aes(fill = type),
             shape = 21,
             size = 1.5) +
  facet_grid(cols = vars(phyto_bin)) +
  scale_fill_manual(values = paletteer::paletteer_d("palettetown::starterspairs")[c(4, 1, 6)]) +
  theme_blank() +
  theme(legend.position = 'bottom',
        strip.text = element_text(size = 7),
        legend.text = element_text(size = 5),
        legend.title = element_blank())

num_connections <- imap(water_nets, function(graph, nm){
  get.edgelist(graph) %>% 
    as.data.frame() %>% 
    mutate(phyto_bin = nm)
}) %>% 
  reduce(rbind) %>% 
  mutate(phyto_bin = factor(phyto_bin,
                            levels = levels(metadata_water$phyto_bin)),
         type_V1 = case_when(V1 %in% micro_tax$Genus_agg ~ '16S',
                             V1 %in% algae_tax$Genus_agg ~ '18S',
                             TRUE ~ 'FTICR-MS'),
         type_V2 = case_when(V2 %in% micro_tax$Genus_agg ~ '16S',
                             V2 %in% algae_tax$Genus_agg ~ '18S',
                             TRUE ~ 'FTICR-MS'),
         connection = case_when(
           type_V1 == '16S' & type_V2 == '16S' ~ 'Microbial - Microbial',
           type_V1 == '18S' & type_V2 == '18S' ~ 'Algae - Algae',
           type_V1 == 'FTICR-MS' & type_V2 == 'FTICR-MS' ~ 'Metabolite - Metabolite',
           (type_V1 == '16S' & type_V2 == '18S') |
             (type_V1 == '18S' & type_V2 == '16S') ~ 'Microbial - Algae',
           (type_V1 == '16S' & type_V2 == 'FTICR-MS') |
             (type_V1 == 'FTICR-MS' & type_V2 == '16S') ~ 'Microbial - Metabolite',
           (type_V1 == '18S' & type_V2 == 'FTICR-MS') |
             (type_V1 == 'FTICR-MS' & type_V2 == '18S') ~ 'Algae - Metabolite'
         ),
         connection = factor(connection, levels = c('Microbial - Metabolite',
                                                    'Metabolite - Metabolite',
                                                    'Microbial - Microbial',
                                                    'Algae - Metabolite',
                                                    'Microbial - Algae',
                                                    'Algae - Algae'))) %>% 
  group_by(phyto_bin, connection) %>% 
  count() 


num_connections_plot <- num_connections %>% 
  ggplot() +
  geom_col(aes(y = connection,
               x = n,
               fill = connection),
           color = 'black',
           show.legend = FALSE) +
  facet_grid(rows = vars(phyto_bin)) +
  paletteer::scale_fill_paletteer_d("nationalparkcolors::Saguaro") +
  theme_bw() +
  theme(panel.grid = element_blank(),
        axis.text.x = element_text(angle = 45, hjust = 1),
        legend.position = 'none',
        axis.title = element_blank(),
        axis.text = element_text(size = 6),
        strip.text = element_text(size = 7),
        legend.text = element_text(size = 5),
        legend.title = element_text(size = 7))

num_connections_plot

num_connections %>% 
  mutate(connection = paste0(connection, ' edges')) %>% 
  pivot_wider(names_from = connection, values_from = n) %>% 
  left_join(df_for_res) %>% 
  write_csv('networks_stats.csv')

lay <- "
AA
BC
"

water_final <- water_net_plots + water_net_stats_plot + free(num_connections_plot) +
  plot_layout(design = lay, widths = c(2, 1)) +
  plot_annotation(tag_levels = 'A') 

water_final

ggsave('outputs/figures_final/figure_6.png', water_final,
       dpi = 300, units = 'mm', width = 180, height = 180)

save.image('outputs/networks.rds')
