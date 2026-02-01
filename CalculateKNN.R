library(tidyverse)
library(dplyr)
library(FNN)
library(parallel)
library(Seurat)


grouped_proportion_matches <- function(matrix_data) {
  match_counts <- apply(matrix_data, 1, function(row) {
    sum(row[2] == row[1])
  })
  df <- data.frame(first_col = matrix_data[, 1], match_counts = match_counts)
  # Calculate the sum of match counts and total comparisons, grouped by the first column
  grouped_sums <- aggregate(cbind(match_counts) ~ first_col, data = df, sum)
  grouped_sums$proportion <- grouped_sums$match_counts / 5  #Where does this go to ? Do I use this proportions thing again? 
  return(grouped_sums[, c("first_col", "proportion")])
}

single_iteration <- function(clones, dta.log, o) {
  split_data <- split(names(clones), clones)
  random_sample <- function(ids) {
    return(sample(ids, 5))}
  subsampled_data <- lapply(split_data, random_sample)
  random <- unlist(subsampled_data, use.names = FALSE)
  cl.dst <- cor((dta.log[o, random]), method = "spearman") 
  cl.csc <- cmdscale(as.dist(1-cl.dst), 2) 
  nn_indices <- get.knnx(cl.csc, cl.csc, k = 2)$nn.index #Why is k=2? 
  col_names <- rownames(cl.csc)
  nn_colnames <- apply(nn_indices, 2, function(idx) col_names[idx])
  nn_clones <- apply(nn_colnames, 2, function(x) clones[x])
  proportion_results <- grouped_proportion_matches(nn_clones)
  return(list(proportion_results = proportion_results, nn_clones = nn_clones))
}

# Function to perform multiple iterations and calculate average proportions
multiple_iterations <- function(clones, dta.log, o, n_iter = 1000) {
  proportion_results <- list()
  nn_clones<-list()
  for (i in 1:n_iter) {
    result <- single_iteration(clones, dta.log, o)
    proportion_results[[i]] <- result$proportion_results
    nn_clones[[i]] <- result$nn_clones
  }
  
  # Combine all iterations into a single data frame
  combined_proportions <- do.call(rbind, proportion_results)
  avg_proportions <- aggregate(proportion ~ first_col, data = combined_proportions, mean)
  # Calculate the expected proportion assuming random distribution
  nrclones<-dim(avg_proportions)[1]
  expected_proportion <- (5-1)/(5*nrclones-1)
  # Calculate the observed/expected ratio and its log2 transformation
  avg_proportions$observed_expected <- avg_proportions$proportion / expected_proportion
  avg_proportions$log2_observed_expected <- log2(avg_proportions$observed_expected)
  # Create a data frame with the connection counts
  combined_nn_clones<-do.call(rbind, nn_clones)
  df <- as.data.frame(combined_nn_clones)
  connection_counts <- df %>%
    group_by(V1, V2) %>%
    summarise(count = n()) %>%
    ungroup()
  return(list(connection_counts = connection_counts, avg_proportions = avg_proportions))
}

process_file <- function(file_path) {
  d <- readRDS(file_path)
  patient_id <- sub(".*/([^/]+)-final_clone_object\\.Rds$", "\\1", file_path) #Final clon object from ASCENT pipeline, after clone refinement
  cell_info <- d[["clones"]] %>% select(clone_id, cells) %>% unnest(cells) 
  cell_info$rna_library_id<-gsub("D_", "R.", cell_info$cells)
  cnts<-readRDS(sub("/clones/.*$", paste0("/", patient_id, "-rna_seurat.Rds"), file_path))
  dta.log<-as.matrix(cnts@assays$RNA@data) #Normalized log transformed data....
  cell_info$clone_id<-paste0(patient_id, "_", cell_info$clone_id)
  cell_info_t<-cell_info%>%filter(!clone_id%in%diploid_clones)%>%filter(rna_library_id%in%cnts$rna_library_id)
  subset_seur<-subset(cnts, cells = gsub("R\\.", "\\.", cell_info_t$rna_library_id))
  clones<-cell_info_t$clone_id
  if (length(table(clones))<2) {
    return(NULL)
  }
  clone.aggrs <- apply(2^dta.log, 1, function(x) {
    sapply(split(x, clones), mean)
  })
  mxs <- apply(clone.aggrs, 2, max)
  o <- order(mxs, decreasing=T)[1:3000]
  clone_counts<-table(clones)
  names(clones)<-cell_info_t$rna_library_id
  names(clones)<-gsub("R", "", names(clones))
  if(any(clone_counts < 8)){
    valid_clones <- names(clone_counts[clone_counts >= 8])
    clones <- clones[clones %in% valid_clones]
    cat("Some clones had less than 7 cells and were removed.") #I had tested in january to do less than 7 and then have the sampling be 5
  }
  print(table(clones))
  if (length(table(clones))<2) {
    return(NULL)
  }
  dta.log <- dta.log[,colnames(dta.log) %in% names(clones)]
  clones <- clones[colnames(dta.log)]
  avg_proportions <- multiple_iterations(clones, dta.log, o, n_iter = 100)
  write_tsv(as.data.frame(clones), file=paste0("/wrk/data/solrun/AtlasPaper/Gini_2501111/", patient_id, "-clonetable.tsv"))
  write_tsv(avg_proportions$avg_proportions, file=paste0("/wrk/data/solrun/AtlasPaper/Gini_2501111/", patient_id, "-avg_proportions_1knn_top3kgenes.tsv"), col_names=TRUE)
  write_tsv(avg_proportions$connection_counts, file=paste0("/wrk/data/solrun/AtlasPaper/Gini_2501111/", patient_id, "-connection_counts_1knn_top3kgenes.tsv"), col_names=TRUE)
}

files #Clone objects from clone refinement scripts in ASCENT pipeline 
results <- mclapply(files, process_file, mc.cores = 3)
    
