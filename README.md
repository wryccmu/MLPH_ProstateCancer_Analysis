Integrative Genomic Profiling for Prostate Cancer Susceptibility

This repository contains the analysis code and workflows for the manuscript "Integrative Genomic Profiling Identifies MLPH as a Candidate Gene in Prostate Cancer".

Overview
The study employs an integrative multi-omics framework to identify and validate susceptibility genes associated with prostate cancer (PCa). The analysis integrates Genome-Wide Association Studies (GWAS) summary statistics with eQTL data using various computational methods.

Analysis Pipeline
The provided R script (Analysis_Pipeline.R) covers the following major analytical steps:
1. Transcriptome-Wide Association Studies (TWAS)
UTMOST: Single-tissue and cross-tissue association tests.
FUSION: Multi-tissue TWAS and conditional analyses using GTEx v8 weights.
2. Gene-Level Association & Prioritization
MAGMA: Gene-based association and tissue specificity analysis.
fastBAT: Gene-level association testing using GCTA.
Venn Diagram: Intersection of candidate genes from different methods.
3. Causal Inference & Fine-Mapping
SMR (Summary-data-based Mendelian Randomization): To test pleiotropic associations.
Colocalization (Coloc): Bayesian colocalization to identify shared causal variants between GWAS and eQTLs.
4. Validation & Clinical Relevance
TCGA Analysis: Differential expression (DESeq2), survival analysis, and clinical correlation (Gleason/ISUP).
Independent Validation: Analysis of GEO (GSE221107) and DKFZ datasets.
5. Functional Enrichment
Pathway enrichment (GO, KEGG, Reactome) using clusterProfiler.

Dependencies
The analysis relies on the following R packages and software tools:
1. R Packages: tidyverse, data.table, DESeq2, survival, survminer, coloc, TwoSampleMR, clusterProfiler, forestplot, ggplot2, ggpubr.
2. External Software:
UTMOST: https://github.com/Joker-Jerome/UTMOST/
FUSION: http://gusevlab.org/projects/fusion/
SMR: https://yanglab.westlake.edu.cn/software/smr/#SMR&HEIDIanalysis/
MAGMA: https://cncr.nl/research/magma/

Data Availability
Publicly available datasets used in this study include:
GWAS Summary Statistics: Downloaded from the GWAS Catalog.
GTEx v8 eQTL Data: Available at the GTEx Portal.
TCGA-PRAD: Accessed via UCSC Xena.

Usage Note
Please adjust the file paths in the script to match your local directory structure. The script is provided for reproducibility and transparency purposes.

Citation
If you use this code or workflow, please cite our manuscript (Citation details to be added upon publication).