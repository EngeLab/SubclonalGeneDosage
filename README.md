# SubclonalGeneDosage

Code and processed data accompanying:
**Principles of subclonal gene dosage across human cancer**  by Sólrún Kolbeinsdóttir, et al.
bioRxiv 2026.03.18, https://doi.org/10.64898/2026.03.15.711906

This repository contains processed single-cell copy-number and RNA count outputs, per-patient clone refinement scripts, and downstream analysis scripts used to study how subclonal copy-number variation affects transcript abundance and cell state across human cancers.

This repository begins from outputs derived from **ASCENT** (https://github.com/EngeLab/ASCENT) and documents how those outputs were refined and converted to gene-level copy-number calls, and used for downstream gene-dosage and clonal-constraint analyses. The computational workflow has two main layers:

1) Raw demultiplexed DNA and RNA FASTQ files are pre-processed within **ASCENT**, which performs alignment, QC, bin-level DNA read counting, RNA count generation, single-cell CNV segmentation, clone calling, and creation of QC'ed RNA Seurat objects.

2) The processed **ASCENT** outputs are refined and analyzed with the scripts in this repository. These include manual review of clone calls, refinement of clone breakpoints, conversion of single-cell bin-level copy number to gene-level copy number, estimation of gene dosage effects, and quantification of transcriptional similarity between genetically defined clones.

<br>

## Repository Structure

| Path | Description |
| --- | --- |
| `PatientData/` | Per-patient processed ASCENT outputs and clone-refinement scripts. Each patient has a separate folder. |
| `PatientData/<patient>/<patient>.R` | Patient-specific clone and breakpoint refinement script. These scripts record the manual/interactive refinement steps used after ASCENT clone calling. |
| `PatientData/<patient>/<patient>-bincounts-10000.tsv.gz` | Single-cell DNA read counts in 10 kb genomic bins. Cells are columns. |
| `PatientData/<patient>/<patient>-rna_counts.tsv.gz` | Gene-by-cell RNA count matrix. |
| `PatientData/<patient>/<patient>_segments.tsv` | Refined CNV segment table for the patient. |
| `PatientData/<patient>/<patient>-clone_heatmap*.png` | Copy-number heatmap from the processed/refined clone calls. |
| `Non-cancer/` | Gene-level copy-number calls and metadata for non-cancer cell populations. |
| `geneExtents_noERCC_sorted.bed` | Reference bed file needed by the scripts below (gene coordinates). |
| `scCN_x_gene.tsv` | Combined gene-by-cell single-cell copy-number matrix for aneuploid cells. |
| `Create_sc_CN_x_gene.R` | Converts refined ASCENT single-cell copy-number calls from genomic bins to gene-level copy-number calls. |
| `CalculateGeneDose.R` | Calculates within-patient gene dosage effects by relating gene-level copy number to matched single-cell RNA abundance. |
| `CalculateKNN.R` | Calculates nearest-neighbor clone similarity / clonal constraint metrics from RNA expression space. |

<br>

## Example analyses

### 1) Pre-processing with ASCENT

Raw data were pre-processed within **ASCENT** (https://github.com/EngeLab/ASCENT)

ASCENT is an end-to-end Snakemake workflow for direct-tagmentation-based single-cell whole-genome sequencing, with optional matched single-cell RNA-seq processing. Here, we used ASCENT to process the raw demultiplexed scWGS-seq and scRNA-seq FASTQ files before the downstream analyses included in this repository.

The main inputs to ASCENT are

- demultiplexed paired-end scWGS-seq FASTQ files,
- (optionally) demultiplexed matched scRNA-seq FASTQ files,
- a seed file linking cell IDs to FASTQ paths,
- and a config file specifying sample paths, genome resources, bin size, and segmentation parameters

ASCENT is run through Snakemake using a conda environment. Please refer to the ASCENT repository for complete installation instructions, resource setup, and configuration details. In brief, the workflow is run as:


```bash
conda env create -f workflow/envs/ASCENT.yaml
snakemake --configfile=config.yaml --use-conda
```

ASCENT outputs are organized by samples, and outputs include:


```text
DNA bin-count matrices
RNA count matrices
RNA Seurat objects
Initial clone calls
Clone heatmaps
Refined or intermediate clone objects
Copy-number segment tables
Allele-specific copy-number outputs
```

For this manuscript, ASCENT outputs were manually reviewed and refined where needed (all manual changes are documented in the patient-specific refinement scripts in this repository). These outputs are the starting point for the analyses below.  

<br>

### 2) Main analyses of the present manuscript 

#### Convert bin-level copy number to gene-level copy number

ASCENT produces single-cell copy-number calls across genomic bins. For the gene dosage analyses in the manuscript, these bin-level calls were converted to gene-level copy-number calls using:

```text
Create_sc_CN_x_gene.R
```

The script maps refined ASCENT copy-number bins to gene coordinates from `geneExtents_noERCC_sorted.bed` , which is also available in this repository. 

For each gene and cell, a gene-level copy-number value is assigned when the bins overlapping that gene have consistent copy-number calls. If the overlapping bins are inconsistent, the value is set to `NA`.

Example:

```r
files <- list.files(
  "/path/to/ASCENT/processed/output",
  pattern = "-final_clone_object_bf_manual\\.Rds$",
  recursive = TRUE,
  full.names = TRUE
)

diploid_clones <- character(0)

source("Create_sc_CN_x_gene.R")

# gene-by-cell copy-number matrices, one per element of 'files'
sc_cn_gene <- do.call(cbind, filesresults)

write.table(
  sc_cn_gene,
  file = "scCN_x_gene.tsv",
  sep = "\t",
  quote = FALSE,
  col.names = NA
)
```

<br>

#### Calculate gene dosage effects

`CalculateGeneDose.R` quantifies, for each gene within each patient, whether subclonal copy-number differences are relayed into RNA expression differences or buffered by dosage compensation.

**The script runs in three "stages", and `files` must be reassigned between each stage**.

**1 — build per-gene, per-cell ploidy/expression tables:**

```r
files <- list.files(
  "/path/to/ASCENT/processed/output",
  pattern = "-rna_seurat\\.Rds$",
  recursive = TRUE,
  full.names = TRUE
)

source("CalculateGeneDose.R")   # run only the first block of the script
```

This produces one `<patient>_sc_PloidyMeanNormalized_RNAcpm_noOutliers.RDS` file per patient.

**2 — filter genes/cells and save filtered tables:**

```r
files <- list.files(
  ".",
  pattern = "_sc_PloidyMeanNormalized_RNAcpm_noOutliers\\.RDS$",
  full.names = TRUE
)

# run only the filtering block of the script (filter_patient_data3 / process_patient_file3)
```

This produces one `<patient>_sc_PloidyMeanNormalized_notRound_RNAcpm_noOutliers_filt.RDS` file per patient.

**3 — fit the dosage regression and write the final dosage table:**

```r
files <- list.files(
  ".",
  pattern = "_sc_PloidyMeanNormalized_notRound_RNAcpm_noOutliers_filt\\.RDS$",
  full.names = TRUE
)

# run only the final regression block of the script
```

The main output is one dosage table per patient:

```text
<patient>_Dosage.tsv
```

Main output columns are:

| Column | Description |
| --- | --- |
| `gene` | Gene identifier. |
| `patient` | Patient identifier. |
| `coefficient` | Observed RNA–copy-number slope (robust regression). |
| `intercept` | Intercept of the robust regression fit. |
| `pvalue` | Nominal p-value for the slope. |
| `expected` | Expected expression per copy. |
| `coef_expected` | Dosage coefficient normalized by expected expression per copy. |
| `rs` | Adjusted R-squared (from the non-robust linear fit). |
| `variance` | Copy-number variance for the gene. |
| `std` | Copy-number standard deviation for the gene. |
| `max_cn` | Maximum observed copy number. |
| `avg_exp` | Average RNA expression. |
| `med_exp` | Median RNA expression. |
| `med_cn` | Median copy number. |

<br>

#### Find candidate dosage-compensated genes

After running `CalculateGeneDose.R`, combine the patient-level dosage tables and identify genes with copy-number variation but limited RNA response.

```r
dosage_files <- list.files(
  path = ".",
  pattern = "_Dosage\\.tsv$",
  full.names = TRUE
)

dosage <- map_dfr(dosage_files, read_tsv) |>
  mutate(padj = p.adjust(pvalue, method = "BH"))

compensated_genes <- dosage |>
  filter(
    !is.na(coef_expected),
    !is.na(padj),
    padj < 0.05,
    variance > 0,
    abs(coef_expected) < 0.25
  ) |>
  arrange(abs(coef_expected))

head(compensated_genes)
```

Candidate dosage-sensitive genes can be identified as genes where RNA expression changes approximately in proportion to copy number:

```r
dosage_sensitive_genes <- dosage |>
  filter(
    !is.na(coef_expected),
    !is.na(padj),
    padj < 0.05,
    variance > 0,
    coef_expected > 0.75,
    coef_expected < 1.25
  ) |>
  arrange(desc(rs))

head(dosage_sensitive_genes)
```

<br>

#### Visualize one gene in one patient

The intermediate RDS files produced by `CalculateGeneDose.R` contain single-cell gene-level copy number and RNA expression values. These can be used to inspect individual gene-patient relationships.

```r
patient <- "BC13" #example
gene <- "ENSG00000141510" #example

gene_data <- readRDS(
  paste0(patient, "_sc_PloidyMeanNormalized_notRound_RNAcpm_noOutliers_filt.RDS")
)[[gene]]

ggplot(gene_data, aes(x = ploidy, y = expr)) +
  geom_point(alpha = 0.4, size = 0.8) +
  geom_smooth(method = "lm", se = FALSE, color = "firebrick") +
  labs(
    title = paste(patient, gene),
    x = "Gene-level copy number",
    y = "RNA expression, CPM"
  ) +
  theme_classic()
```

This plot is useful for checking whether a dosage-compensated or dosage-sensitive gene is supported by a consistent single-cell trend.

<br>

#### Calculate clone-level transcriptional similarity

`CalculateKNN.R` measures whether cells from the same clones are more similar in RNA expression space than expected by chance.

The script loads refined clone objects, matches clone labels to RNA cells, samples cells from each clone, and calculates nearest-neighbor enrichment in expression space.

Example:

```r
files <- list.files(
  "/path/to/ASCENT/processed/output",
  pattern = "-final_clone_object\\.Rds$",
  recursive = TRUE,
  full.names = TRUE
)

diploid_clones <- character(0)

source("CalculateKNN.R")
```

Higher observed/expected same-clone nearest-neighbor enrichment indicates that cells from the same genetic clone are transcriptionally more similar than expected by random mixing.

<br>

## Citation

If you use this repository, please cite:

Kolbeinsdóttir et al. **Principles of subclonal gene dosage across human cancer**. bioRxiv 2026.03.15.711906.  
https://doi.org/10.64898/2026.03.15.711906
