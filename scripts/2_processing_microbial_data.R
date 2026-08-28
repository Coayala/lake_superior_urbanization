library(tidyverse)

# 16S ----

asv_taxonomy <- read_tsv('data/amplicon_seq/16S_Batch1_Baltimore_taxonomy.tsv') %>% 
  mutate(ASV_ID = paste0('ASV_', str_pad(n():1, width = 7, pad = '0'))) %>% 
  separate_wider_delim(Taxon, 
                       names = c('Domain', 'Phylum', 'Class', 'Order', 
                                 'Family', 'Genus', 'Species'),
                       delim = ';',
                       too_few = "align_start") %>% 
  select(ASV_ID, everything())

write_csv(asv_taxonomy, 'data/processed/asv_16s_taxonomy.csv')

asv_ids <- asv_taxonomy %>% 
  select(ASV_ID, `Feature ID`)

asv_all <- read_tsv('data/amplicon_seq/16S_Batch1_Baltimore_final_ASV_table.tsv',
                    skip = 1) %>% 
  left_join(asv_ids, by = c('#OTU ID' = 'Feature ID'))

asv_lsnerr <- asv_all %>% 
  select(ASV_ID, contains('AL-'), contains('BA-'), contains('KI-'),
         contains('MI-'), contains('NO-'), contains('PO-')) %>% 
  column_to_rownames(var = 'ASV_ID')

asv_lsnerr_long <- asv_lsnerr %>% 
  rownames_to_column(var = 'ASV_ID') %>% 
  pivot_longer(!ASV_ID, names_to = 'SampleID', values_to = 'counts') %>% 
  filter(counts > 0) %>% 
  mutate(SampleID = str_replace_all(SampleID, '-', '_'),
         SampleID = str_replace(SampleID, '(.*)_(\\d{2})_(\\d{2})_(\\d{4})_(.*)', '\\1_\\5_\\2_\\3_\\4'),
         SampleID = str_replace(SampleID, 'water', 'W'),
         SampleID = str_replace(SampleID, 'sed', 'S'))

asv_lsnerr_ready <- asv_lsnerr_long %>% 
  pivot_wider(names_from = 'SampleID', values_from = 'counts', values_fill = 0)

write_csv(asv_lsnerr_ready, 'data/processed/asv_16s_all_features.csv')

asv_lsnerr_water <- asv_lsnerr_long %>% 
  filter(str_detect(SampleID, '_W_')) %>% 
  filter(counts > 0) %>% 
  pivot_wider(names_from = 'SampleID', values_from = 'counts', values_fill = 0)

write_csv(asv_lsnerr_water, 'data/processed/asv_16s_water_features.csv')

asv_lsnerr_sed <- asv_lsnerr_long %>% 
  filter(str_detect(SampleID, '_S_')) %>% 
  filter(counts > 0) %>% 
  pivot_wider(names_from = 'SampleID', values_from = 'counts', values_fill = 0)

write_csv(asv_lsnerr_sed, 'data/processed/asv_16s_sediment_features.csv')

# 18S ----

amp_18S_tax <- read_tsv('data/amplicon_seq/18S_Batch1_taxonomy.tsv') %>% 
  mutate(ASV_ID = paste0('18S_', str_pad(n():1, width = 7, pad = '0'))) %>% 
  separate_wider_delim(Taxon, 
                       names = c('Domain', 'Phylum', 'Class', 'Order', 
                                 'Family', 'Genus', 'Species'),
                       delim = ';',
                       too_few = "align_start") %>% 
  select(ASV_ID, everything())


amp_18S_tax %>% 
  filter(Domain == 'd__Eukaryota',
         !is.na(Phylum)) %>% 
  select(Phylum, Class) %>% 
  distinct() %>% 
  write_csv('data/processed/temp_18s_tax.csv')

# Algal phyla/classes to keep
algal_phyla <- c(
  "p__Chlorophyta",
  "p__Ochrophyta",
  "p__Diatomea",
  "p__Dinoflagellata",
  "p__Cryptophyceae",
  "p__Prymnesiophyceae",
  "p__Pavlovophyceae",
  "p__Florideophycidae",
  "p__Mesostigmatophyceae"  # present in your table; treated as algal
)

# Green algal streptophyte classes within Phragmoplastophyta
phrag_algal_classes <- c("c__Charophyceae", "c__Zygnematophyceae", "c__Mesostigmatophyceae")

# Algal class within Euglenozoa
euglenozoa_algal_classes <- c("c__Euglenida")

algal_features_tax <- amp_18S_tax %>% 
  filter(Phylum %in% algal_phyla |
           (Phylum == "p__Phragmoplastophyta" & Class %in% phrag_algal_classes) |
           (Phylum == "p__Euglenozoa" & Class %in% euglenozoa_algal_classes)) %>% 
  select(ASV_ID, everything())

write_csv(algal_features_tax, 'data/processed/algae_18s_taxonomy.csv')

algal_features_ids <- algal_features_tax %>% 
  select(ASV_ID, `Feature ID`)

algal_abun <- read_tsv('data/amplicon_seq/18S_Batch1_ASV_table.tsv',
                         skip = 1) %>% 
  pivot_longer(!`#OTU ID`, names_to = 'SampleID', values_to = 'counts') %>%
  inner_join(algal_features_ids, by = c('#OTU ID' = 'Feature ID')) %>% 
  select(-`#OTU ID`)

algal_lsnerr <- algal_abun %>% 
  filter(str_detect(SampleID, 'AL-|BA-|KI-|MI-|NO-|PO-')) %>% 
  filter(counts > 0) %>% 
  mutate(SampleID = str_replace_all(SampleID, '-', '_'),
         SampleID = str_replace(SampleID, '(.*)_(\\d{2})_(\\d{2})_(\\d{4})_(.*)', '\\1_\\5_\\2_\\3_\\4'),
         SampleID = str_replace(SampleID, 'water_18s', 'W'),
         SampleID = str_replace(SampleID, 'sed_18s', 'S'))

algal_lsnerr_ready <- algal_lsnerr %>% 
  pivot_wider(names_from = 'SampleID', values_from = 'counts', values_fill = 0)

write_csv(algal_lsnerr_ready, 'data/processed/algae_18s_all_features.csv')

algal_water <- algal_lsnerr %>% 
  filter(str_detect(SampleID, '_W_')) %>% 
  filter(counts > 0) %>% 
  pivot_wider(names_from = 'SampleID', values_from = 'counts', values_fill = 0)

write_csv(algal_water, 'data/processed/algae_18s_water_features.csv')

algal_sed <- algal_lsnerr %>% 
  filter(str_detect(SampleID, '_S_')) %>% 
  filter(counts > 0) %>% 
  pivot_wider(names_from = 'SampleID', values_from = 'counts', values_fill = 0)

write_csv(algal_sed, 'data/processed/algae_18s_sediment_features.csv')
