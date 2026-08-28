# Check adducts
solve_adducts <- function(df){
  deprot <- df %>% 
    select(`Molecular Formula`, Adduct) %>% 
    filter(is.na(Adduct))
  
  cl_ion <- df %>% 
    select(`Molecular Formula`, Adduct) %>% 
    filter(Adduct == 'Cl')
  
  cl37_ion <- df %>% 
    select(`Molecular Formula`, Adduct) %>% 
    filter(Adduct == '37Cl')
  
  intersect_all <- intersect(deprot$`Molecular Formula`,
                             cl_ion$`Molecular Formula`) %>% 
    intersect(cl37_ion$`Molecular Formula`)
  
  intersect_deprot_cl <- intersect(deprot$`Molecular Formula`,
                                   cl_ion$`Molecular Formula`) %>% 
    setdiff(intersect_all)
  
  intersect_deprot_cl37 <- intersect(deprot$`Molecular Formula`,
                                     cl37_ion$`Molecular Formula`) %>% 
    setdiff(intersect_all)
  
  intersect_cl_cl37 <- intersect(cl_ion$`Molecular Formula`,
                                 cl37_ion$`Molecular Formula`) %>% 
    setdiff(intersect_all)
  
  df_check <- df %>% 
    mutate(check = case_when(
      Adduct == 'Cl' & `Molecular Formula` %in% c(intersect_all,
                                                  intersect_deprot_cl,
                                                  intersect_deprot_cl37) ~ 'remove',
      Adduct == '37Cl' & `Molecular Formula` %in% c(intersect_all,
                                                    intersect_deprot_cl,
                                                    intersect_deprot_cl37) ~ 'remove',
      Adduct == '37Cl' & `Molecular Formula` %in% c(intersect_cl_cl37) ~ 'remove',
      TRUE ~ 'keep'
    )) %>% 
    filter(check == 'keep') %>% 
    select(-check)
  
  return(df_check)
  
}

# Filter data based on prevalence
filter_data <- function(data, min_value = 1, min_count){
  
  data_filt <- data[rowSums(data > min_value) >= min_count,] 
  
  return(data_filt)
}

filter_low_var <- function(data, percentage_filt){
  
  vars <- matrixStats::rowVars(as.matrix(data))
  
  vars_rank <- rank(vars, ties.method = 'random')
  
  nremove <- length(vars) * percentage_filt
  
  data_filt <- data[vars_rank > nremove,]
  
  return(data_filt)
  
}


filter_high_abundance <- function(data, percentage_filt){
  
  vars <- rowSums(as.matrix(data))
  
  vars_rank <- rank(vars, ties.method = 'random')
  
  nremove <- length(vars) * percentage_filt
  
  data_filt <- data[vars_rank > nremove,]
  
  return(data_filt)
  
}


calculate_nmds <- function(data, distance){
  
  dist <- vegdist(data, method = distance)
  
  nmds <- metaMDS(dist, 
                  distance = distance,
                  k = 3,
                  try = 100,
                  trymax = 200,
                  maxit = 1000)
  
  cat(crayon::green('NMDS stress is : ', nmds$stress))
  
  return(nmds)
  
}

calculate_permanova <- function(data, metadata, distance, formula){
  
  dist <- vegdist(data, method = distance)
  
  permanova <- adonis2(as.formula(formula),
                       data = metadata,
                       method = distance,
                       by = 'terms')
  
  return(permanova)
  
}

calculate_mantel <- function(spec_name, spec, env, spec_method = 'bray',
                             mantel_method = 'pearson'){
  
  common_samples <- intersect(rownames(spec), env$SampleID)
  
  spec_filt <- spec[common_samples,]
  
  env_filt <- env %>% 
    filter(SampleID %in% common_samples) %>% 
    select(SampleID, where(is.numeric)) %>% 
    column_to_rownames(var = 'SampleID')
  
  env_filt <- env_filt[common_samples,]
  
  env_filt <- decostand(env_filt, method = 'standardize')
  
  spec_dist <- vegdist(spec, method = spec_method)
  
  mantel_list <- map(colnames(env_filt), function(e){
    param_values <- env_filt %>% 
      select(all_of(e))
    
    param_dist <- vegdist(param_values, method = 'euclidean')
    
    mantel_res <- mantel(spec_dist, param_dist, method = mantel_method)
    
    res <- data.frame(spec = spec_name,
                      env = e,
                      r = mantel_res$statistic,
                      p.value = mantel_res$signif)
    
    return(res)
  }) %>% reduce(rbind)
  
  return(mantel_list)
}

prepare_for_mixomics <- function(fticr, micro, algae, metadata, group_col,
                                 perc_fil = .6, remove_samps = NULL){
  
  fticr <- fticr %>% 
    column_to_rownames('Molecular_Formula')
  
  micro <- micro %>% 
    column_to_rownames(var = 'ASV_ID')
  
  algae <- algae %>% 
    column_to_rownames(var = 'ASV_ID')
  
  common_samples <- intersect(metadata$SampleID, colnames(fticr)) %>% 
    intersect(., colnames(micro)) %>% 
    intersect(., colnames(algae)) %>% 
    sort()
  
  if(!is.null(remove_samps)){
    common_samples <- common_samples[!common_samples %in% remove_samps]
  }
  
  fticr_filt <- fticr[,common_samples]
  fticr_prev <- filter_data(fticr_filt, min_count = 15)
  fticr_vars_filt <- filter_low_var(fticr_prev, percentage_filt = perc_fil)
  fticr_norm <- scale(decostand(t(fticr_vars_filt), method = 'total'))
  
  print(glue::glue('FTICR surviving features {ncol(fticr_norm)}'))
  
  micro_filt <- micro[,common_samples]
  micro_prev <- filter_data(micro_filt, min_count = 3)
  micro_vars_filt <- filter_low_var(micro_prev, percentage_filt = perc_fil)
  micro_norm <- scale(decostand(t(micro_vars_filt), method = 'total'))
  colnames(micro_norm) <- colnames(t(micro_vars_filt))
  rownames(micro_norm) <- rownames(t(micro_vars_filt))
  
  print(glue::glue('Micro surviving features {ncol(micro_norm)}'))
  
  algae_filt <- algae[,common_samples]
  algae_prev <- filter_data(algae_filt, min_count = 3)
  algae_vars_filt <- filter_low_var(algae_prev, percentage_filt = perc_fil)
  algae_norm <- scale(decostand(t(algae_vars_filt), method = 'total'))
  colnames(algae_norm) <- colnames(t(algae_vars_filt))
  rownames(algae_norm) <- rownames(t(algae_vars_filt))
  
  print(glue::glue('Algae surviving features {ncol(algae_norm)}'))
  
  response <- metadata %>% 
    column_to_rownames(var = 'SampleID') %>% 
    dplyr::select(all_of(group_col))
  
  response_ready <- response[common_samples,]
  
  return(list(X = list(fticr = fticr_norm,
                       micro = micro_norm,
                       algae = algae_norm),
              Y = response_ready))
  
}

mixomics_design_matrix <- function(X){
  res1 <- pls(X$fticr, X$micro, ncomp = 1)
  print(cor(res1$variates$X, res1$variates$Y))
  
  res2 <- pls(X$fticr, X$algae, ncomp = 1)
  print(cor(res2$variates$X, res2$variates$Y))
  
  res3 <- pls(X$micro, X$algae, ncomp = 1)
  print(cor(res3$variates$X, res3$variates$Y))
}

prepare_for_correlation <- function(fticr, 
                                    micro, 
                                    algae, 
                                    metadata,
                                    group_var,
                                    min_count_fticr = 13,
                                    min_count_micro = 3,
                                    min_count_algae = 3,
                                    percentage_filt = c(.8, .8, .8),
                                    remove_samps = NULL){
  
  
  common_samples <- intersect(metadata$SampleID, colnames(fticr)) %>% 
    intersect(., colnames(micro)) %>% 
    intersect(., colnames(algae)) %>% 
    sort()
  
  com <<- common_samples
  
  if(!is.null(remove_samps)){
    common_samples <- common_samples[!common_samples %in% remove_samps]
  }
  
  fticr_filt <- fticr[,common_samples]
  fticr_prev <- filter_data(fticr_filt, min_count = min_count_fticr)
  
  
  micro_filt <- micro[,common_samples]
  micro_prev <- filter_data(micro_filt, min_count = min_count_micro)
  
  
  algae_filt <- algae[,common_samples]
  algae_prev <- filter_data(algae_filt, min_count = min_count_algae)
  
  conds <- unique(metadata[[group_var]])
  
  kept_samples <- data.frame(dataset = c('FTICR-MS', '16S', '18S'),
                             global = c(nrow(fticr_prev), 
                                        nrow(micro_prev), nrow(algae_prev)))
  
  mats <- map(conds, function(cd){
    
    samps <- metadata %>% 
      filter(SampleID %in% common_samples,
             .data[[group_var]] == cd) %>% 
      pull(SampleID)
    
    fticr_cond <- fticr_prev[,samps]
    fticr_cond_prev <- filter_data(fticr_cond, min_count = length(samps)*.3)
    fticr_filt_abun <- filter_high_abundance(fticr_cond_prev, 
                                             percentage_filt = percentage_filt[1])
    fticr_cond_norm <- decostand(t(fticr_filt_abun), method = 'total')
    
    micro_cond <- micro_prev[,samps]
    micro_cond_prev <- filter_data(micro_cond, min_count = 3)
    micro_filt_abun <- filter_high_abundance(micro_cond_prev, 
                                             percentage_filt = percentage_filt[2])
    micro_cond_norm <- decostand(t(micro_filt_abun), method = 'total')
    
    
    algae_cond <- algae_prev[,samps]
    algae_cond_prev <- filter_data(algae_cond, min_count = 3)
    algae_filt_abun <- filter_high_abundance(algae_cond_prev, 
                                             percentage_filt = percentage_filt[3])
    algae_cond_norm <- decostand(t(algae_filt_abun), method = 'total')
    
    kept_samples[[as.character(cd)]] <<- c(ncol(fticr_cond_norm),
                                           ncol(micro_cond_norm),
                                           ncol(algae_cond_norm))
    
    temp <- cbind(fticr_cond_norm / mean(rowSums(fticr_cond_norm)), 
                  micro_cond_norm / mean(rowSums(micro_cond_norm)), 
                  algae_cond_norm / mean(rowSums(algae_cond_norm)))
    
    temp <- temp / rowSums(temp)
    
    
    return(temp)
    
  })
  
  print(kept_samples)
  
  names(mats) <- conds
  
  return(mats)
  
}

get_cor <- function(data, p_thres, cor_thres){
  
  data_cor <- Hmisc::rcorr(data, method = 'spearman')
  
  data_cor$r[upper.tri(data_cor$r, diag = FALSE)] <- NA
  data_cor$P[upper.tri(data_cor$P, diag = FALSE)] <- NA
  
  data_r <- data_cor$r %>% 
    as.data.frame() %>% 
    rownames_to_column(var = 'from') %>% 
    pivot_longer(!from, names_to = 'to', values_to = 'cor') %>% 
    drop_na() 
  
  data_p <- data_cor$P %>% 
    as.data.frame() %>% 
    rownames_to_column(var = 'from') %>% 
    pivot_longer(!from, names_to = 'to', values_to = 'pval') %>% 
    drop_na() 
  
  print(glue::glue('Total correlations: {nrow(data_r)}'))
  
  data_final <- inner_join(data_r, data_p, by = c('from', 'to')) %>% 
    mutate(p_adj = p.adjust(pval, 'fdr')) %>% 
    filter(p_adj < p_thres,
           abs(cor) > cor_thres)
  
  perc_surv <- round(nrow(data_final) / nrow(data_r) * 100, 2)
  
  print(glue::glue('Total surviving correlations: {nrow(data_final)} ({perc_surv}%)'))
  
  return(data_final)
  
}

cbind.fill<-function(...){
  nm <- list(...) 
  nm<-lapply(nm, as.matrix)
  n <- max(sapply(nm, nrow)) 
  do.call(cbind, lapply(nm, function (x) 
    rbind(x, matrix(, n-nrow(x), ncol(x))))) 
}

undetermined_genus <- function(genus, family, order, class, phylum, domain,
                               na_tokens = c("_NA_", "")) {
  
  clean <- function(x) {
    x <- as.character(x)
    x[x %in% na_tokens] <- NA_character_
    x
  }
  
  genus  <- clean(genus)
  family <- clean(family)
  order  <- clean(order)
  class  <- clean(class)
  phylum <- clean(phylum)
  domain <- clean(domain)
  
  lowest <- coalesce(family, order, class, phylum, domain)
  
  ifelse(!is.na(genus),
         genus,
         ifelse(is.na(lowest),
                "Undetermined genus",
                paste0("Undetermined genus of ", lowest)))
}

extract_ridges_data <- function(titan.out) {
  
  sppmax <- titan.out %>%
    pluck("sppmax") %>%
    tibble::as_tibble() %>%
    mutate(id = row.names(titan.out$sppmax)) %>%
    rename("Q5" = "5%","Q10" = "10%", "Q50" = "50%", "Q90"="90%", "Q95" = "95%")
  
  num.dcr <- sum(sppmax$filter == 1L)
  num.ncr <- sum(sppmax$filter == 2L)
  
  sppmax_filter_index <- which(sppmax$filter > 0) #changed name of index for pure/reliable taxa (more intuitive)
  
  gdf <- sppmax_filter_index %>% #use of new pure/reliable filter index
    map_dfr(~
              cbind(
                tibble::tibble(
                  "chk_pts" = sort(titan.out$metricArray[.x,2,])
                ),
                sppmax %>% slice(.x)
              )
    ) %>%
    mutate(filter = case_when(
      (filter == 1) ~ -1L,
      (filter == 2) ~ +1L
    ))
  
  gdf <- gdf %>%
    arrange(desc(purity), desc(reliability), desc(z.median)) %>%
    filter(Q5 < chk_pts, chk_pts < Q95) #changed to Q5 and Q95 to reflect renaming
  
  
  return(gdf)
}
