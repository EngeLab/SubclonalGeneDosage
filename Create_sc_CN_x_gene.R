library(data.table)
library(dplyr)
library(tidyverse)
library(GenomicRanges)
library(copynumber)
library(parallel)
library(ComplexHeatmap)
library(circlize)
library(grid)
library(ape)
library(mgsub)

#Function for gene bins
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



library(data.table)

#try this example vcf from GitHub

bins<-read_tsv("../ASCENT/resources/goodbins-10000.bed")
genes<-read.table("../grch38-gdc/geneExtents_noERCC_sorted.bed")
gene.bins<-get_gene_bins(genes, bins)
gene.bins<-as.data.frame(gene.bins)
rownames(gene.bins)<-gene.bins$gene
dim(gene.bins)

# Step 2: Define the processing function
process_file <- function(file_path, gene.bins, diploid_clones) {
  # Read the RDS file
  d <- readRDS(file_path)
  patient_id <- sub(".*/([^/]+)-final_clone_object_bf_manual\\.Rds$", "\\1", file_path)
  print(patient_id)
  
  # Extract clones data
  cn <- as.data.frame(d[["cells"]]$cn)
  colnames(cn) <- d[["cells"]]$dna_library_id
  clone_slot <- names(d[["cells"]])[max(grep("clone_", names(d[["cells"]])))]
  d_filtered <- d$cells %>%
    filter(!is.na(.data[[clone_slot]]), .data[[clone_slot]] != "0") %>%
    mutate(patient_clone = paste0(patient_id, "_", .data[[clone_slot]])) %>%
    filter(!patient_clone %in% diploid_clones) #If diploid clones should be skipped 
  #d_filtered<-d$cells%>%filter(!is.na(.data[[clone_slot]]))
  cn <- cn[, colnames(cn) %in% d_filtered$dna_library_id, drop = FALSE]
  dim(cn)
  # Vectorized collapse of bins per gene
  idx_list <- Map(seq, gene.bins$bin_start, gene.bins$bin_end)   # list of indices per gene
  names(idx_list) <- rownames(gene.bins)
  
  # Vectorized collapse of bins per gene with progress
  res_list <- lapply(seq_along(idx_list), function(i) {
    gene_name <- names(idx_list)[i]
    idx <- idx_list[[i]]
    if (i %% 50 == 0) cat("Processing gene", i, ":", gene_name, "\n")
    vals <- cn[idx, , drop = FALSE]
    is_const <- apply(vals, 2, function(v) all(v == v[1]))
    if (!all(is_const, na.rm = TRUE)) {
      out <- rep(NA, ncol(vals))
    } else {
      out <- vals[1, ]  # use first bin’s values (they’re all the same)
    }
    out
  })
  my.cn.matrix <- do.call(rbind, res_list)
  rownames(my.cn.matrix) <- names(idx_list)
  colnames(my.cn.matrix) <- colnames(cn)
  colnames(my.cn.matrix) <- paste0(colnames(my.cn.matrix))
  return(my.cn.matrix)
}
# Step 3: Process files in parallel
files #Clone objects created by ASCENT pipeline, after clone refinement 
diploid_clones #If diploid clones should be skipped 
filesresults <- mclapply(files, process_file, gene.bins = gene.bins, diploid_clones = diploid_clones, mc.cores = 4)



