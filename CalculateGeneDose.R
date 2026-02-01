library(Seurat)
library(tidyverse)
library(cowplot)
library(scales)
library(ggrepel)
library(parallel)
source("workflow/scripts/general.R")
library(GenomicRanges)
library(MASS)
library(data.table)

get_gene_bins<-function(genes, bins){
  gr_genes <- GRanges(seqnames = genes$V1,
                      ranges = IRanges(start = genes$V2, end = genes$V3),
                      gene = genes$V5)
  
  # Convert the second tibble to a GRanges object
  gr_bins <- GRanges(seqnames = bins$chr,
                     ranges = IRanges(start = bins$start_coord, end = bins$end_coord),
                     bin = bins$bin)
  
  # Find overlaps between genes and bins
  overlaps <- findOverlaps(gr_genes, gr_bins)
  
  third_tibble <- tibble(
    gene = mcols(gr_genes)$gene[queryHits(overlaps)],
    bin_filt = mcols(gr_bins)$bin[subjectHits(overlaps)],
    bin_start = start(gr_bins)[subjectHits(overlaps)],
    bin_end = end(gr_bins)[subjectHits(overlaps)],
    original_order = queryHits(overlaps)
  )
  
  # Group by gene and summarize the bin ranges, keeping the original order
  gene.bins <- third_tibble %>%
    group_by(gene, original_order) %>%
    summarize(
      bin_start = min(bin_filt),
      bin_end = max(bin_filt),
      bin_start = min(bin_start),
      bin_end = max(bin_end),
      .groups = 'drop'
    ) %>%
    arrange(original_order)
  
  # Remove the original_order column
  gene.bins <- gene.bins %>% select(-original_order)
  
  # Display the result
  return(gene.bins)
}


bins<-read_tsv("../ASCENT/resources/goodbins-10000.bed")
genes<-read.table("../grch38-gdc/geneExtents_noERCC_sorted.bed")
gene.bins<-get_gene_bins(genes, bins)
gene.bins<-as.data.frame(gene.bins)
rownames(gene.bins)<-gene.bins$gene

genecnts_r<-read.table("scCN_x_gene.tsv", header=TRUE) 
rownames(genecnts_r)<-rownames(gene.bins)

#Normalize to mean 
genecnts<-genecnts_r %>%
  mutate(across(everything(), ~ . / mean(., na.rm=TRUE)))

rownames(genecnts)<-rownames(gene.bins)

colnames(genecnts)<-gsub("D_", "\\.", colnames(genecnts))
colnames(genecnts_r)<-gsub("D_", "\\.", colnames(genecnts_r))

files #Seurat objects of mRNA data
for(file in files){
  d<-readRDS(file)
  patient_id <- sub(".*/(.+?)-rna_seurat.Rds$", "\\1", file)
  cnts<-d@assays$RNA@counts
  colnames(cnts)
  use<-intersect(colnames(cnts), colnames(genecnts))
  genecnts_r[,use]
  keep_genes <- apply(genecnts_r[,use], 1, function(x) {
    tab <- table(x)
    sum(tab >= 8) >= 2
  })
  mat <- as.matrix(genecnts[keep_genes, ..use]) #data.table issue?
  rownames(mat) <- rownames(genecnts_r)[keep_genes]
  detect_quantile_outliers <- function(x, lower_q=0.01, upper_q=0.99) {
    lower <- quantile(x, lower_q, na.rm=TRUE)
    upper <- quantile(x, upper_q, na.rm=TRUE)
    x < lower | x > upper
  }
  outlier_mask <- t(apply(mat, 1, detect_quantile_outliers))
  mat[outlier_mask] <- NA
  genecnts_r<-as.matrix(genecnts_r)
  genecnts_r[outlier_mask]<-NA
  o<-rownames(genecnts_r[keep_genes,use])
  max_cn_df <- data.frame(
    gene_id = rownames(genecnts_r[o, use]),
    max_cn = apply(genecnts_r[o, use], 1, max, na.rm = TRUE)
  ) 
  dta<-cnts[,use]
  dta_cpm <- sweep(dta, 2, colSums(dta), FUN = "/") * 1e6
  dta_f<-dta_cpm[rownames(dta_cpm)%in%o,]
  dna_f<-mat[rownames(dta_f), use]
  if (is.null(dim(dta_f)) || nrow(dta_f) < 1) {
    next
  } 
  if(dim(dna_f)[1]<1){
    next
  }
  avg_expr <- data.frame(
    gene_id = rownames(dta_f),
    avg_expr = apply(dta_f, 1, mean, na.rm = TRUE)
  ) 
  med_expr <- data.frame(
    gene_id = rownames(dta_f),
    med_expr = apply(dta_f, 1, median, na.rm = TRUE)
  ) 
  med_cn <- data.frame(
    gene_id = rownames(dna_f),
    med_cn = apply(dna_f, 1, median, na.rm = TRUE)
  )
  df.expr<-dta_f%>% as.data.frame %>% rownames_to_column("gene_id") %>% gather(cell_id, expr, -gene_id)
  df.ploidy<-dna_f%>% as.data.frame %>% rownames_to_column("gene_id") %>% gather(cell_id,ploidy,-gene_id)
  df.comb<-left_join(df.expr, df.ploidy, by=c("cell_id", "gene_id"))
  df.comb$patient_id<-patient_id
  df.comb<-left_join(df.comb, max_cn_df)
  df.comb<-left_join(df.comb, avg_expr)
  df.comb<-left_join(df.comb, med_expr)
  df.comb<-left_join(df.comb, med_cn)
  nested_sep_a <- split(df.comb, df.comb$gene_id)
  saveRDS(nested_sep_a, file=paste0("../", patient_id, "_sc_PloidyMeanNormalized_RNAcpm_noOutliers.RDS"))
}

  
filter_patient_data3 <- function(df) {
  df_filtered <- df %>%
    group_by(gene_id) %>%
    filter(
      mean(expr, na.rm = TRUE) > 100,
      sum(expr > 0, na.rm = TRUE) / n() > 0.5
    ) %>%
    ungroup()
  
  df_filtered <- df_filtered %>%
    group_by(gene_id) %>%
    filter(max(ploidy, na.rm=TRUE) - min(ploidy, na.rm=TRUE) > 0.2)
  
  if (nrow(df_filtered) == 0) return(NULL)
  return(df_filtered)
}


n_cores <- 8  

process_patient_file3 <- function(file) {
  patient_id <- sub(".*/(.+?)_sc_PloidyMeanNormalized_notRound_RNAcpm_noOutliers\\.RDS$", "\\1", file)
  message("Processing patient: ", patient_id)
  
  nested_sep_a <- readRDS(file)
  df_all <- do.call(rbind, nested_sep_a)
  filtered_df <- filter_patient_data3(df_all)
  if (is.null(filtered_df)) {
    message("No genes passed filter for ", patient_id, " – skipping save")
    return(NULL)
  }
  
  nested_filtered <- split(filtered_df, filtered_df$gene_id)
  save_file <- paste0("../", 
                      patient_id, "_sc_PloidyMeanNormalized_notRound_RNAcpm_noOutliers_filt.RDS")
  
  saveRDS(nested_filtered, file = save_file)
  message("Saved filtered data to ", save_file)
  
  return(patient_id)
}

files #Nested files from earlier step

results <- mclapply(files, process_patient_file3, mc.cores = 8)


extract_coefficient_robust <- function(df) {
  df <- df[complete.cases(df[, c("expr", "ploidy")]), ]
  if (length(unique(df$ploidy)) < 2) {
    return(NA_real_)
  }
  fit <- rlm((expr) ~ ploidy, data = df, psi = psi.huber)
  s <- summary(fit)
  coef_est <- s$coefficients["ploidy", "Value"]
  return(coef_est)
}

extract_intercept_robust <- function(df) {
  df <- df[complete.cases(df[, c("expr", "ploidy")]), ]
  if (length(unique(df$ploidy)) < 2) {
    return(NA_real_)
  }
  fit <- rlm(expr ~ ploidy, data = df, psi = psi.huber)
  s <- summary(fit)
  intercept_est <- s$coefficients["(Intercept)", "Value"]
  return(intercept_est)
}

extract_coefficient <- function(df) {
  df <- df[complete.cases(df[, c("expr", "ploidy")]), ]
  if (length(unique(df$ploidy)) < 2) {
    return(NA_real_)
  }
  fit <- lm(expr ~ ploidy, data = df)
  s <- summary(fit)
  coef_est <- s$coefficients["ploidy", "Estimate"]
  rs<-s$adj.r.squared
  return(coef_est)
}

extract_rsquared <- function(df) {
  df <- df[complete.cases(df[, c("expr", "ploidy")]), ]
  if (length(unique(df$ploidy)) < 2) {
    return(NA_real_)
  }
  fit <- lm(expr ~ ploidy, data = df)
  s <- summary(fit)
  rs<-s$adj.r.squared
  return(rs)
}

extract_Pvalue_robust <- function(df) {
  df <- df[complete.cases(df[, c("expr", "ploidy")]), ]
  if (length(unique(df$ploidy)) < 2) {
    return(NA_real_)}
    fit <- rlm((expr) ~ ploidy, data = df, psi = psi.huber)
    s <- summary(fit)
    coef_est <- s$coefficients["ploidy", "Value"]
    se_est   <- s$coefficients["ploidy", "Std. Error"]
    t_stat <- coef_est / se_est
    p_value <- 2 * pt(-abs(t_stat), df = nrow(df) - 2)
    return(p_value)
}

extract_Pvalue <- function(df) {
  df <- df[complete.cases(df[, c("expr", "ploidy")]), ]
  if (length(unique(df$ploidy)) < 2) {
    return(NA_real_)}
  fit <- lm((expr) ~ ploidy, data = df)
  s <- summary(fit)
  coef_est <- s$coefficients["ploidy", "Estimate"]
  se_est   <- s$coefficients["ploidy", "Std. Error"]
  t_stat <- coef_est / se_est
  p_value <- 2 * pt(-abs(t_stat), df = nrow(df) - 2)
  return(p_value)
}
  
compute_norm_exp <- function(gene_data) {
  gene_data <- gene_data[complete.cases(gene_data[, c("expr", "ploidy")]), ]
  avg <- mean(gene_data$expr) / mean(gene_data$ploidy)
  return(avg)
}

extract_variance<-function(df){
  vari<-df%>%group_by(gene_id)%>%summarize(vari=var(ploidy,na.rm=TRUE))
  return(vari)
}
extract_standardd<-function(df){
  std<-df%>%group_by(gene_id)%>%summarize(std=sd(ploidy))
  return(std)
}
library(MASS)
select<-dplyr::select

process_patient_file3 <- function(file) {
  patient_id <- sub(".*/(.+?)_sc_PloidyMeanNormalized_notRound_RNAcpm_noOutliers_filt\\.RDS$", "\\1", file)
  d <- readRDS(file)
  Expected <- mclapply(d, compute_norm_exp)
  Pvalue <- mclapply(d, extract_Pvalue_robust)
  Coefficients <- mclapply(d, extract_coefficient_robust)
  rsquared <- mclapply(d, extract_rsquared)
  varian<-mclapply(d, extract_variance)
  std<-mclapply(d, extract_standardd)
  int<-mclapply(d, extract_intercept_robust)
  coef_f <- Filter(function(x) length(x) > 0, Coefficients)
  int_f <- Filter(function(x) length(x) > 0, int)
  pval_f <- Filter(function(x) length(x) > 0, Pvalue)
  exp_f <- Filter(function(x) length(x) > 0, Expected)
  rs_f <- Filter(function(x) length(x) > 0, rsquared)
  varian<-Filter(function(x) length(x)>0, varian)
  std<-Filter(function(x) length(x)>0, std)
  df.all <- as.data.frame(do.call(rbind, coef_f))
  colnames(df.all) <- "coefficient"
  pval_df <- as.data.frame(t(as.data.frame(pval_f)))
  df.all$pvalue <- pval_df$V1
  t <- as.data.frame(t(as.data.frame(exp_f)))
  df.all$expected <- t$V1
  df.all$coef_expected <- df.all$coefficient / df.all$expected
  rs_d<-as.data.frame(t(as.data.frame(rs_f)))
  df.all$rs<-rs_d$V1
  df.all$patient <- patient_id
  df.all$gene <- rownames(df.all)
  std<-do.call(rbind, std)
  varian<-do.call(rbind, varian)
  colnames(varian)<-c("gene", "variance")
  colnames(std)<-c("gene", "std")
  df.all<-left_join(df.all, varian)%>%left_join(std)
  intdf<-do.call(rbind, int)
  df.all$intercept<-intdf[,1]
  gene_max_cn <- tibble(gene_id = names(d),
                        max_cn = sapply(d, function(x) unique(x$max_cn)[1]))
  gene_avg_exp <- tibble(gene_id = names(d),
                         avg_expr = sapply(d, function(x) mean(x$expr)[1]))
  gene_med_exp <- tibble(gene_id = names(d),
                         med_expr = sapply(d, function(x) median(x$expr, na.rm=TRUE)[1]))
  gene_med_cn <- tibble(gene_id = names(d),
                        med_cn = sapply(d, function(x) median(x$ploidy, na.rm=TRUE)[1]))
  colnames(gene_avg_exp)<-c("gene", "avg_exp")
  colnames(gene_max_cn)<-c("gene", "max_cn")
  colnames(gene_med_exp)<-c("gene", "med_exp")
  colnames(gene_med_cn)<-c("gene", "med_cn")
  df.all<-left_join(df.all, gene_max_cn)%>%left_join(gene_avg_exp)%>%left_join(gene_med_exp)%>%left_join(gene_med_cn)
  out_file <- paste0("../",
                     patient_id, "_Dosage.tsv")
  write_tsv(df.all, file = out_file)
  return(out_file)
}

files #Filtered files

results <- mclapply(files, process_patient_file3, mc.cores = 6)

