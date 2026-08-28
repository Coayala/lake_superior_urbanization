# Processing data for LSNNER
library(readxl)
library(furrr)
library(tidyverse)

source('scripts/my_functions.R')

all_files <- list.files('data/Results_20240830/',
                        full.names = TRUE)

files_lsnerr <- all_files[str_detect(all_files, 'AL_|BA_|KI_|MI_|NO_|PO_') &
                            all_files != 'data/Results_20240830/KI_W_09_20_2023_r1_Mag_10Jun24_300SA_p03_40_1_19055.xlsx']

files_blank <- all_files[str_detect(all_files, 'QC_Blank')]

plan(multisession, workers = 12)

blank_dataframes <- future_map(files_blank, function(path){
  data <- read_excel(path, sheet = 'Sheet1') 
  
  data_filt <- solve_adducts(data) %>% 
    drop_na(`Molecular Formula`) %>% 
    rename(Molecular_Formula = `Molecular Formula`) %>% 
    mutate(Molecular_Formula = ifelse(!is.na(Adduct),
                                        glue::glue('{Molecular_Formula} {Adduct}1'),
                                        Molecular_Formula),
           qc_name = str_remove(filename, '_Mag.*')) %>% 
    select(Molecular_Formula, qc_name, filename) %>% 
    distinct()
  
}) %>% reduce(rbind)

blank_formulas <- blank_dataframes %>% 
  group_by(Molecular_Formula, qc_name) %>% 
  mutate(n = n()) %>% 
  filter((qc_name == 'QC_Blank_r1' & n == 12) |
           (qc_name == 'QC_Blank_r2' & n == 14) |
           (qc_name == 'QC_Blank_r3' & n == 8)) %>% 
  ungroup() %>% 
  select(Molecular_Formula) %>% 
  distinct()

data_frames <- future_map(files_lsnerr, function(path){
  
  # Rounding data to be able to merge peaks that are highly similar to one another,
  # For masses with molecular formula, keeping only those with the best score
  
  data <- read_excel(path, sheet = 'Sheet1') %>% 
    select(-...1) %>% 
    drop_na(`Molecular Formula`)
  
  data_filt_blanks <- solve_adducts(data) %>% 
    rename(Molecular_Formula = `Molecular Formula`, mz = `Calibrated m/z`) %>% 
    # mutate(Molecular_Formula = ifelse(!is.na(Adduct),
    #                                   glue::glue('{Molecular_Formula} {Adduct}1'),
    #                                   Molecular_Formula)) %>%
    # mutate(Cl = ifelse(Adduct == 'Cl', 1, 0), .after = S) %>% 
    filter(!Molecular_Formula %in% blank_formulas$Molecular_Formula,
           `Is Isotopologue` == 0,
           `Ion Type` != 'adduct') %>% 
    select(SampleID = filename, mz, `Peak Height`, 
           `Confidence Score`, `m/z Error (ppm)`, Molecular_Formula, 
           C, H, N, O, P, S)
  
  data_ready <- data_filt_blanks %>% 
    mutate(SampleID = str_replace(SampleID, '_S_(\\d{4})(\\d{2})(\\d{2})', '_S_\\2_\\3_\\1'),
           SampleID = str_remove(SampleID, '(?<=r[0-3])_.*'),
           mz = mz * 1000000,
           mz = ceiling(mz),
           mz = mz / 1000000,
           mz = format(mz, 6)) %>% 
    separate_wider_delim(SampleID, names = c('site', 'hab', 'month', 
                                             'day', 'year', 'rep'), delim = '_') %>% 
    mutate(day = str_pad(day, 2, pad = '0')) %>% 
    unite(SampleID, site, hab, month, day, year, rep, sep = '_')
  
  peak_abundances <- data_ready %>% 
    select(Molecular_Formula, SampleID, Intensity = `Peak Height`) %>% 
    group_by(Molecular_Formula, SampleID) %>% 
    summarise(Intensity = sum(Intensity)) %>% 
    ungroup()
  
  peak_annot <- data_ready %>% 
    select(-c(`Peak Height`)) %>% 
    distinct() %>% 
    select(Molecular_Formula, everything())
  
  res <- list(abundances = peak_abundances,
              annotation = peak_annot)
})


# Putting all the data together and summarising results as the average between replicates
# A peak is considered only if it appears in at least two replicates

all_peak_abundances <- map(data_frames, ~.x$abundances) %>% reduce(rbind) 

peak_abundances_derep <- all_peak_abundances %>% 
  mutate(SampleID = str_remove(SampleID, '_r[1-3].*')) %>% 
  group_by(SampleID, Molecular_Formula) %>% 
  mutate(rep_count = n()) %>% 
  group_by(SampleID) %>% 
  filter(rep_count == max(rep_count)) %>%
  group_by(SampleID, Molecular_Formula) %>%
  summarise(Intensity = mean(Intensity)) %>% 
  pivot_wider(names_from = SampleID, values_from = Intensity, values_fill = 0)

peak_abundances_derep %>%
  pivot_longer(!Molecular_Formula, names_to = 'SampleID', values_to = 'value') %>%
  filter(value > 0) %>%
  group_by(SampleID) %>%
  count() %>%
  ggplot() +
  geom_col(aes(x = SampleID,
               y = n),
           color = 'black',
           fill = 'steelblue') +
  theme_bw() +
  theme(axis.text.x = element_text(angle = 45, hjust = 1),
        strip.text.x = element_text(angle = 90))

all_annotations <- map(data_frames, ~.x$annotation) %>% reduce(plyr::rbind.fill) %>% 
  filter(Molecular_Formula %in% peak_abundances_derep$Molecular_Formula)

all_annotations_consensus <- all_annotations %>% 
  mutate(SampleID = str_remove(SampleID, '_r[1-3].*')) %>% 
  group_by(SampleID, Molecular_Formula) %>% 
  slice_max(order_by = `Confidence Score`, n = 1, with_ties = FALSE) %>% 
  group_by(Molecular_Formula) %>% 
  slice_max(order_by = `Confidence Score`, n = 1, with_ties = FALSE) %>% 
  select(-c(`Confidence Score`)) %>% 
  rename(Error_ppm = `m/z Error (ppm)`) %>% 
  ungroup() %>% 
  mutate(mz = as.numeric(mz)) %>% 
  mutate(across(where(is.numeric), ~ifelse(is.na(.x), 0, .x))) 

all_annotations_ready <- all_annotations_consensus %>%  
  mutate(OC = O / C,
         HC = H / C,
         NOSC = 4 - ((4*C + H - 3*N - 2*O + 5*P - 2*S)/
                       C),
         GFE = 60.3 - 28.5*NOSC,
         DBE = 1 + 0.5*(2*C - H + N + P),
         AI = (1 + C - O - S - 0.5*(H + N + P))/
           (C - O - S - N - P),
         AI_mod = (1 + C - 0.5*O - S -0.5*(N + P + H))/
           (C - 0.5*O - N - S - P),
         AI_mod = ifelse(AI_mod < 0, 0, AI_mod),
         AI_mod = ifelse(is.infinite(AI_mod), 0, AI_mod),
         AI = ifelse(is.infinite(AI), 0, AI),
         AI = ifelse(AI < 0, 0, AI)) %>% 
  mutate(Class = case_when(between(OC, 0, 0.3) & between(HC, 1.5, 2.5) ~ 'Lipid',
                           between(OC, 0, 0.125) & between(HC, 0.8, 1.5) ~ 'Unsat. HC',
                           between(OC, 0, 0.95) & between(HC, 0.2, 0.8) ~ 'Cond. HC',
                           between(OC, 0.3, 0.55) & between(HC, 1.5, 2.3) ~ 'Protein',
                           between(OC, 0.55, 0.7) & between(HC, 1.5, 2.2) ~ 'Amino sugar',
                           between(OC, 0.7, 1.5) & between(HC, 1.5, 2.5) ~ 'Carbohydrate',
                           between(OC, 0.125, 0.65) & between(HC, 0.8, 1.5) ~ 'Lignin',
                           between(OC, 0.65, 1.1) & between(HC, 0.8, 1.5) ~ 'Tannin'))

write_csv(all_annotations_ready, 'data/processed/fticr_peak_annotation.csv')

# Separating data tables by habitat ----

peak_abundances_water <- peak_abundances_derep %>% 
  pivot_longer(!Molecular_Formula, names_to = 'SampleID', values_to = 'intensity') %>% 
  filter(str_detect(SampleID, '_W_'),
         intensity > 0) %>% 
  pivot_wider(names_from = SampleID, values_from = intensity, values_fill = 0)

write_csv(peak_abundances_water, 'data/processed/fticr_water_features.csv')

peak_abundances_soil <- peak_abundances_derep %>% 
  pivot_longer(!Molecular_Formula, names_to = 'SampleID', values_to = 'intensity') %>% 
  filter(str_detect(SampleID, '_S_'),
         intensity > 0) %>% 
  pivot_wider(names_from = SampleID, values_from = intensity, values_fill = 0)

write_csv(peak_abundances_soil, 'data/processed/fticr_sediment_features.csv')

