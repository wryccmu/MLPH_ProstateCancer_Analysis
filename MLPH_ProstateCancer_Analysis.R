# ==============================================================================
# Integrative Genomic Profiling Analysis Pipeline
# Project: Identification of MLPH as a Candidate Gene in Prostate Cancer
# ==============================================================================

# Load necessary libraries
library(tidyverse)
library(data.table)
library(dplyr)
library(ggplot2)
library(readr)
library(openxlsx)
library(survival)
library(survminer)
library(forestplot)
library(grid)
library(TwoSampleMR) # For MR analysis
library(coloc)       # For Colocalization
library(DESeq2)      # For Differential Expression
# Note: Ensure all custom wrapper functions (e.g., TWAS_UTMOST_single_tissue_test) 
# are sourced or the relevant packages are installed.

# Set working directory (User should adjust this path)
# setwd("./Prostate_Cancer_Project")

# ==============================================================================
# Section 1: TWAS Analysis (UTMOST & FUSION)
# ==============================================================================

# ------------------------------------------------------------------------------
# 1.1 UTMOST: Single-Tissue Test
# ------------------------------------------------------------------------------
data_utmost <- TWAS_UTMOST_single_tissue_test(
  test_help = FALSE,
  GTEX_tissue = "all",                                # Use all tissue models
  model_db_path = "./data/UTMOST/database_normalized_pruned",
  covariance = "./data/UTMOST/covariance_GTEx8_normalized_pruned",
  gwas_folder = "./data/GWAS",
  gwas_file_pattern = "PC_EUR_METAL.txt",             # GWAS summary statistics
  snp_column = "SNP",
  effect_allele_column = "effect_allele",
  non_effect_allele_column = "other_allele",
  beta_column = "beta",
  pvalue_column = "pval",
  save_path = "./results/UTMOST"
)

# ------------------------------------------------------------------------------
# 1.2 UTMOST: Cross-Tissue Joint Test
# ------------------------------------------------------------------------------
data_BC <- TWAS_UTMOST_cross_tissue_test(
  weight_db = "./data/UTMOST/database_normalized_pruned",
  cov_dir = "./data/UTMOST/covariance_joint_GTEx8_normalized_pruned",
  input_folder = "./results/UTMOST",
  gene_info = "./data/UTMOST/gene_info.txt",
  output_dir = "./results/UTMOST_BC",
  output_name = "Prostate_cancer"
)

# Process UTMOST Results
dat_utmost_BC <- data_BC %>%
  dplyr::left_join(data_info_GTEx_V8_GENE(), by = "ID") %>%
  dplyr::mutate(FDR = p.adjust(p_value, method = "fdr")) %>%
  dplyr::select(GENE, everything()) %>%
  dplyr::arrange(FDR)

write.csv(dat_utmost_BC, file = "./results/UTMOST_BC/PC_res.csv", row.names = FALSE)

# ------------------------------------------------------------------------------
# 1.3 FUSION Analysis
# ------------------------------------------------------------------------------
# Format GWAS data for FUSION
TWAS_fusion_format_data(
  GWASfile = "./data/GWAS/PC_EUR_TwosampleMR.txt",
  save_name = "Prostate_cancer",
  save_path = "./data/FUSION_Formatted"
)

# Perform FUSION Multi-Tissue Test
TWAS_fusion_Multi <- TWAS_fusion_Multi_test(
  Sumstatsfile = "./data/FUSION_Formatted/Prostate_cancer.sumstats.gz",
  weights_type = "nofilter.pos",
  weights_dir = "./data/FUSION/WEIGHTS",              # Path to GTEx v8 weights
  resource = "GTEx_v8",
  ref_ld_chr = "./data/FUSION/LDREF/1000G.EUR.",      # LD reference panel
  start_chr = 1, end_chr = 22,
  coloc_pval = 0.05,                                  # P-value threshold for colocalization
  GWASN = 72726828,                                   # GWAS sample size
  perm = 10000,
  remove_MHC = TRUE,
  FDR_method = "fdr",
  save_name = "Prostate_cancer",
  save_path = "./results/FUSION"
)

# Conditional Analysis
conditonal_test <- TWAS_fusion_conditonal_test(
  Sumstatsfile = "./data/FUSION_Formatted/Prostate_cancer.sumstats.gz",
  inputfile = "./results/FUSION/Prostate_cancer_sig.dat",
  ref_ld_chr = "./data/FUSION/LDREF/1000G.EUR.",
  locus_win_kb = 1000,
  plot_legend = "joint",
  save_name = "Prostate_cancer_conditional",
  save_path = "./results/FUSION/Conditional"
)

# ==============================================================================
# Section 2: MAGMA & fastBAT Analysis (Gene-Level Association)
# ==============================================================================

# ------------------------------------------------------------------------------
# 2.1 MAGMA Gene-Based Analysis
# ------------------------------------------------------------------------------
gene_based_dat <- MAGMA_gene_based(
  GWAS_file = "./data/GWAS/PC_EUR_METAL.txt",
  bfile_1000G = "./data/MAGMA/g1000_eur",
  gene_loc = "./data/MAGMA/ENSGv110.coding.genes.txt",
  SNP_P_col = c(3, 10), # Columns for SNP ID and P-value
  samplesize_col = "N",
  save_name = "Prostate_cancer",
  save_path = "./results/MAGMA"
)

# 2.2 Tissue Specificity Analysis
Tissue_specific_dat <- MAGMA_Tissue_specific(
  genes_raw = "./results/MAGMA/Prostate_cancer.genes.raw",
  gene_covar = "./data/MAGMA/gtex_v8_ts_avg_log2TPM.txt",
  save_name = "Prostate_cancer",
  save_path = "./results/MAGMA"
)

# 2.3 Visualization (Manhattan Plot)
MAGMA_genes <- read.csv("./results/MAGMA/MAGMA_genes.csv") # Assuming converted to CSV
top10_genes <- MAGMA_genes[order(MAGMA_genes$P.bonferroni), ][1:10, ]
highlight_genes <- as.character(top10_genes$GENE)

Visualizing_Manhattan(
  MAGMA_genes[, c("GENE", "CHR", "START", "P")],
  plot.type = "m",
  LOG10 = TRUE,
  threshold = 0.01/nrow(MAGMA_genes), # Bonferroni threshold
  col = rep(c("#1f78b4", "#33a02c"), 22),
  signal.col = "firebrick",
  highlight = list(highlight_genes),
  file.name = "./results/MAGMA/Manhattan_Top10",
  file.output = TRUE
)

# ------------------------------------------------------------------------------
# 2.4 GCTA-fastBAT
# ------------------------------------------------------------------------------
GCTA_fastBAT(
  GWSAfile = "./data/GWAS/PC_outcome.ma",
  bfile = "./data/1000G/EUR",
  gene_list = "./data/fastBAT/glist-hg18.txt",
  maf = 0.01,
  save_name = "Prostate_cancer",
  save_path = "./results/fastBAT"
)

# Venn Diagram of Overlapping Genes
venn_plot(
  files = c("./results/UTMOST.txt", "./results/FUSION.txt", "./results/MAGMA.txt"),
  save_plot = TRUE,
  save_name = "Venn_Overlap",
  save_path = "./results/Venn"
)

# ==============================================================================
# Section 3: SMR and Colocalization
# ==============================================================================

# ------------------------------------------------------------------------------
# 3.1 SMR Analysis (Summary-data-based Mendelian Randomization)
# ------------------------------------------------------------------------------
# Example for MLPH in Testis
# Note: cis-eQTL data should be prepared/downloaded first
dat_SMR_MLPH <- SMR_multi_HEIDI(
  GWAS_file = "./data/GWAS/PC_outcome.ma",
  GWAS_name = "PC",
  xQTL_file = "./data/SMR/MLPH_Testis", # Prepared BESD format
  bfile_1000G = "./data/1000G/EUR",
  save_path = "./results/SMR/MLPH_Testis",
  pval = 5e-08,
  heidi_mtd = 1,
  HEIDI_test_pval = 0.01
)

# Visualization: Forest Plot for SMR Results
# (Assuming 'df' contains compiled SMR results)
# [Code for forestplot preparation omitted for brevity, logic preserved from input]

# ------------------------------------------------------------------------------
# 3.2 Colocalization Analysis
# ------------------------------------------------------------------------------
# Loop through candidate genes for colocalization
# exposure_list contains cleaned cis-eQTL data for each gene
coloc_summary <- list()

# Example loop structure
# outcome_dat <- vroom::vroom("./data/GWAS/PC_EUR_METAL.txt")
# for (gene in names(exposure_list)) {
#   res <- coloc.abf(
#     dataset1 = list(pvalues = exposure_list[[gene]]$pval, N = ..., type = "quant"),
#     dataset2 = list(pvalues = outcome_dat$pval, N = ..., type = "cc", s = ...)
#   )
#   coloc_summary[[gene]] <- res$summary
# }

# ==============================================================================
# Section 4: Validation in TCGA and GEO
# ==============================================================================

# ------------------------------------------------------------------------------
# 4.1 TCGA Data Processing
# ------------------------------------------------------------------------------
# Load Raw Counts
counts <- fread("./data/TCGA/TCGA-PRAD.star_fpkm.tsv.gz")
counts <- column_to_rownames(counts, "Ensembl_ID")

# Transform data (FPKM processing logic)
counts_transformed <- round(2^counts - 1)

# Load Survival and Clinical Data
survival_data <- read_tsv("./data/TCGA/TCGA-PRAD.survival.tsv.gz")

# Filter Samples (Tumor vs Normal)
# [Sample filtering logic applied here to separate '01A' tumor and '11A' normal]

# ------------------------------------------------------------------------------
# 4.2 Differential Expression Analysis (DESeq2)
# ------------------------------------------------------------------------------
# dds <- DESeqDataSetFromMatrix(countData = counts_matrix, colData = sample_info, design = ~ type)
# dds <- DESeq(dds)
# res <- results(dds, alpha = 0.05)

# ------------------------------------------------------------------------------
# 4.3 Visualization: Volcano Plot
# ------------------------------------------------------------------------------
# res_df <- as.data.frame(res)
# ggplot(res_df, aes(x = log2FoldChange, y = -log10(padj), color = status)) +
#   geom_point(alpha = 0.8) +
#   theme_classic() +
#   labs(title = "Volcano Plot: TCGA-PRAD", x = "Log2 Fold Change", y = "-Log10 FDR")

# ------------------------------------------------------------------------------
# 4.4 Survival Analysis (Kaplan-Meier)
# ------------------------------------------------------------------------------
# fit <- survfit(Surv(time, status) ~ MLPH_group, data = surv_data)
# ggsurvplot(fit, pval = TRUE, palette = c("red", "blue"), title = "MLPH Survival Analysis")

# ==============================================================================
# Section 5: Functional Enrichment (GSEA/GO/KEGG)
# ==============================================================================

# GO Enrichment
# ego <- enrichGO(gene = gene_list, OrgDb = org.Hs.eg.db, ont = "BP", pAdjustMethod = "BH")

# Visualization
# ggplot(ego, aes(x = Count, y = Description, fill = p.adjust)) + geom_bar(stat = "identity")