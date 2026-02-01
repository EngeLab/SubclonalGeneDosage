#Clone refinement 
#Clone and breakpoint refinement 

setwd("/wrk/resources/ASCENT/")
library(tidyverse)
library(GenomicRanges)
library(copynumber)
library(parallel)
library(ComplexHeatmap)
library(circlize)
library(grid)
library(ape)
library(ggbeeswarm)
library(patchwork)
library(circlize)
options(scipen = 999)
try(RhpcBLASctl::blas_set_num_threads(1))
try(RhpcBLASctl::omp_set_num_threads(1))
source("workflow/scripts/clone_functions_noAdjust.R")
library(mgsub)

# Setup
patient_id <- "MEL4" #Change this  
threads = 12

# Defaults and load patient-specific parameters
#These are decided based on visual observation of different gammas from the pipeline output
#It is possible that different sc_gammas need to be run until desired outcome is achieved
default_params <- list(
  binsize = 40000,
  binsize_refine=10000,
  run = "../path" 
  sc_gamma = 0.5,
  sc_method = "umap",
  clone_gamma = 1,
  clone_min_bins = 10,
  clone_boundary_filter = 30
)

p<-default_params
print(unlist(p))
default_params$run

# Paths
clone_file <- file.path(p$run,patient_id,"clones", paste0(patient_id,"-clones-",p$sc_method,"-g",p$sc_gamma,"-",p$binsize,".txt"))
counts_file <- file.path(p$run,patient_id,paste0(patient_id,"-bincounts-",p$binsize_refine,".tsv.gz"))
normal_counts_file <- paste0("resources/normals_scaling-normals_150bp_231218-", p$binsize_refine, ".tsv.gz") 
sf<-read.table(paste0(p$run,"/", patient_id, "/clones/", patient_id, "-scalefactors-g", p$sc_gamma, "-", p$binsize, ".txt"), col.names = c("dna_library_id", "scale_factor"))
#logodds<-read_tsv(paste0(p$run, "/", patient_id, "/clones/", patient_id, "-log_odds_df-scCN-", p$binsize, "-g", p$sc_gamma, ".tsv"))
#scps <-read_tsv(paste0(p$run, "/", patient_id, "/clones/", patient_id, "-scps-scCN-", p$binsize, "-g", p$sc_gamma, ".txt"))

bins_all <- load_bins(bins_file = paste0("resources/fixed-",p$binsize_refine,".bed"),
                      map_file = paste0("resources/fixed-",p$binsize_refine,".map.txt"),
                      gc_file = paste0("resources/fixed-",p$binsize_refine,".gc.txt"),
                      cytoband_file = "/wrk/resources/genomes/hg38-iGenome-ERCC/cytoBand.txt.gz")
bins_good <- read_tsv(paste0("resources/goodbins-",p$binsize_refine,".bed"), skip=1,
                      col_names=c("chr","start","end","id"), col_select=1:4, show_col_types = F) # NOTE: Fixed at the 37bp good bin indices
counts <- as.matrix(data.table::fread(counts_file))
clones <- read_tsv(clone_file) %>% select(dna_library_id, clone=clone_final)

#Create single cell level scale factor 
# logodds<-left_join(sf, logodds)
# logodds$correct_scalefactor<-logodds$scale_factor*logodds$multiplication
# logodds <- logodds %>%
#   mutate(correct_scalefactor = coalesce(correct_scalefactor, scale_factor))
# 
# clones<-left_join(clones, logodds)

meta_seed <- read_tsv(file.path(p$run, patient_id, paste0(patient_id,"-metadata_long.tsv")))
if(file.exists(file.path(p$run, patient_id, paste0(patient_id,"-rna_phases.txt")))){
  meta_phase <- read_tsv(file.path(p$run, patient_id, paste0(patient_id,"-rna_phases.txt")))
} else {
  meta_phase <- data.frame(cell_id=character(0), cell_phase=character(0))
}
if(file.exists(file.path(p$run, patient_id, "qc", paste0(patient_id, "-qc_rna.tsv")))) {
  meta_qc_rna <- read_tsv(file.path(p$run, patient_id, "qc", paste0(patient_id, "-qc_rna.tsv"))) %>% 
    mutate(cell_id=rna_to_cellid(rna_library_id)) %>% select(-rna_library_id, -starts_with("fq"))
} else {
  meta_qc_rna <- data.frame(cell_id=character(0))
}
meta_qc_dna <- read_tsv(file.path(p$run, patient_id, "qc", paste0(patient_id, "-qc_dna.tsv"))) %>% 
  mutate(cell_id=dna_to_cellid(dna_library_id)) %>% select(-dna_library_id, -starts_with("dna_frac"), -starts_with("fq"))

cell_data <- meta_seed %>% 
  left_join(meta_phase, by="cell_id") %>% 
  left_join(meta_qc_rna, by="cell_id") %>% 
  left_join(meta_qc_dna, by="cell_id") %>% 
  left_join(clones, by="dna_library_id") %>% 
  #left_join(logodds)%>%
  select(dna_library_id, clone, everything()) %>% 
  filter(!is.na(dna_library_id)) # Added 250128: Hit-picking in some plates will mean different number of RNA vs DNA libraries in a plate 

# Load cnv data

d <- create_pseudobulk_analysis(counts_matrix = counts, 
                                bins_info = bins_all, 
                                good_bins = bins_good$id, 
                                cell_metadata = cell_data,
                                normal_counts = normal_counts_file)

# Processing
d <- normalize_counts(d, methods=c("ft_lowess", "gcmap"))
d <- call_segments(d, gamma=p$clone_gamma, norm_segments = "ft_lowess_normal", norm_ratio="gcmap_normal", verbose=T)
d <- merge_small_segments(d, current="initial", revision="merged", min_bins_filter=10, boundary_filter=40, update_clones=T)
d <- calc_cn_integers(d) 
plot_clone_heatmap(d, show_chr = T) 
d <- split_mixed_clones(d, residual_threshold = 0.3, improvement_threshold = 0.8, update_clones = T, verbose=F, plot=T)
plot_clone_heatmap(d, show_chr = T)
d <- remove_bad_clones(d)
plot_clone_heatmap(d, show_chr=T)
###ATTENTION GO TO THE SOURCE CODE AND CHANGE SCALE FACTOR MAX TO 2.5 OTHERWISE DIPLOID CELLS LOOK LIKE 3n 
calc_cn_integers <- function(data, subset=NULL, scale_range=c(1.2, 2.5)){
  stopifnot("Incorrect scale factor range"=!is.null(scale_range) & length(scale_range)==2)
  s <- seq(scale_range[1], scale_range[2], length.out=100)
  
  cat(sprintf("\nCalculating scale factors and copy number integers (scale range %s to %s)\n", scale_range[1], scale_range[2]))
  
  run_idx = TRUE # Default run all clones
  if(!is.null(subset)) {
    run_idx <- data[["clones"]][["clone_id"]] %in% subset
    if(sum(run_idx)==0) stop("Subset does not match any clones")
    cat("Using subset of clones:",paste(subset,collapse=", "),"\n")
  }
  
  data[["clones"]][run_idx,] <- data[["clones"]][run_idx,] %>% 
    mutate(
      scale_tests = map(segment_bins, ~sapply(s, function(sf) manhattan.dist(sf, .x, na.rm = T))),
      scale_factor = map(scale_tests, ~s[which.min(.x)]),
      cn = map2(segment_bins, scale_factor, ~round(.x*.y)),
      residuals = map2(segment_means, scale_factor, ~abs(.x*.y - round(.x*.y)))
    )
  return(data)
}
d2 <- refine_segments_from_cn(d) 
plot_clone_heatmap(d2, show_chr=T)
d2 <- mask_high_residuals(d2, max_residual = 0.3, clone_filter_fraction=0.3, update_clones=T) #Mask high residuals again? 
plot_clone_heatmap(d2, show_chr=T)
d<-d2
d<- merge_duplicate_clones(d)
d <- remove_small_clones(d, min_size_clone = 2)
d<-fuzzy_merge_clones(d)

### Re-calculate single cell copy numbers based on the refined segments 
d <- calc_cell_cn(d)
d<-recall_cells(d, mad=5)
d <- remove_small_clones(d, min_size_clone = 5)

#Single cell copynumber heatmap
png(file=paste0(p$run,"/", patient_id, "/clones/", patient_id, "-final_clone_heatmap_bc.png"), width=2400,height=1400,units="px",res=150)
plot_cell_heatmap(d, filtered=TRUE, smooth_bins = 10, annotate="timepoint", annotate_colors=timepoint_cols)
dev.off()

#Clone heatmap and per clone chromosome profiles 
#This is key to analyse if your clones are high quality and if the breakpoints detected are accurate 
# pdf(file=file.path(p$run, patient_id, "/clones/", paste0(patient_id, "-clones_by_chr_bc.pdf")), width=12, height=max(8, nrow(d$clones)*1.3))
# plot_clone_heatmap(d, show_chr=T, clone_types=T, only_divergent = F)
# for(chr in levels(d$bins$all$chr)){
#   plot_clone_detail(d, region = chr)
# }
# dev.off()

#And then remove cells that don't fit well: 
#Remove cells that don't fit well 
write_rds(d, file.path(paste0(p$run,"/", patient_id, "/clones/", patient_id, "-final_clone_object_bf_manual.Rds")))
d <- remove_bad_cells(d, max_diff_bins = 5000, update_clones=T)
d <- remove_small_clones(d, min_size_clone = 5)

png(file=paste0(p$run,"/", patient_id, "/clones/", patient_id, "-final_clone_heatmap_manual.png"), width=2400,height=1400,units="px",res=150)
plot_cell_heatmap(d, filtered=TRUE, smooth_bins = 10, annotate="timepoint", annotate_colors=timepoint_cols)
dev.off()

#Clone heatmap and per clone chromosome profiles 
#This is key to analyse if your clones are high quality and if the breakpoints detected are accurate 
pdf(file=file.path(p$run, patient_id, "/clones/", paste0(patient_id, "-clones_by_chr_manual.pdf")), width=12, height=max(8, nrow(d$clones)*1.3))
plot_clone_heatmap(d, show_chr=T, clone_types=T, only_divergent = F)
for(chr in levels(d$bins$all$chr)){
  plot_clone_detail(d, region = chr)
}
dev.off()

# Final clones
clone_slot <- names(d$cells)[max(grep("clone_", names(d$cells)))]
clones_final <- tibble(dna_library_id=d$cells$dna_library_id,
                       clone=d$cells[[clone_slot]],
                       dna_reads=d$cells$bam_read_pairs,
                       rna_counts=d$cells$rna_counts,
                       rna_phase=d$cells$cell_phase,
                       timepoint=d$cells$timepoint)
# clones_final <- unnest(d$clones, cols="cells") %>% select(dna_library_id=cells, clone_id, revision)
write_tsv(clones_final, file.path(p$run, patient_id, "/clones", paste0(patient_id, "-clones_final.txt")))

calc_cn_integers <- function(data, subset=NULL, scale_range=c(1.2, 4.5)){
  stopifnot("Incorrect scale factor range"=!is.null(scale_range) & length(scale_range)==2)
  s <- seq(scale_range[1], scale_range[2], length.out=100)
  
  cat(sprintf("\nCalculating scale factors and copy number integers (scale range %s to %s)\n", scale_range[1], scale_range[2]))
  
  run_idx = TRUE # Default run all clones
  if(!is.null(subset)) {
    run_idx <- data[["clones"]][["clone_id"]] %in% subset
    if(sum(run_idx)==0) stop("Subset does not match any clones")
    cat("Using subset of clones:",paste(subset,collapse=", "),"\n")
  }
  
  data[["clones"]][run_idx,] <- data[["clones"]][run_idx,] %>% 
    mutate(
      scale_tests = map(segment_bins, ~sapply(s, function(sf) manhattan.dist(sf, .x, na.rm = T))),
      scale_factor = map(scale_tests, ~s[which.min(.x)]),
      cn = map2(segment_bins, scale_factor, ~round(.x*.y)),
      residuals = map2(segment_means, scale_factor, ~abs(.x*.y - round(.x*.y)))
    )
  return(data)
}

# Save Rds
write_rds(d, file.path(paste0(p$run,"/", patient_id, "/clones/", patient_id, "-final_clone_object_manual.Rds")))


