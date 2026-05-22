#!/usr/bin/env Rscript

############################################################
# TAX4FUN2 + FUNCTIONAL REDUNDANCY INDEX PIPELINE
# Grara Desert Ecosystem
# Ubuntu 22 safe
############################################################

suppressPackageStartupMessages({
  library(phyloseq)
  library(Tax4Fun2)
  library(Biostrings)
  library(fs)
})

############################################################
# PATHS
############################################################

base_path <- "/home/bio/Genomics/dada2_github/bulbul/samuel"
setwd(base_path)

path_to_reference_data <- "/home/bio/Genomics/dada2_github/EasyMicrobiomeR/Tax4Fun2_ReferenceData_v2"

input_root  <- file.path(base_path, "Tax4Fun2_input")
output_root <- file.path(base_path, "Tax4Fun2_prediction")

dir_create(input_root)
dir_create(output_root)

############################################################
# LOAD BLAST WRAPPER
############################################################

source("/home/bio/Genomics/dada2_github/EasyMicrobiomeR/4.The_best_practice_R_pipeline/function/runRefBlast2.R")

############################################################
# CHECK BLAST
############################################################

if (system("which blastn", intern = TRUE) == "")
  stop("blastn not found")

if (system("which makeblastdb", intern = TRUE) == "")
  stop("makeblastdb not found")

message("BLAST detected: ", system("which blastn", intern = TRUE))

############################################################
# MAIN FUNCTION
############################################################

run_tax4fun_region <- function(ps_file, region_name){
  
  message("==========================================")
  message("Processing region: ", region_name)
  
  ##########################################################
  # LOAD PHYLOSEQ
  ##########################################################
  
  ps <- readRDS(ps_file)
  
  ps <- subset_samples(ps, Ecosystem == "Grara")
  ps <- prune_samples(sample_sums(ps) > 0, ps)
  
  # Optional rare ASV filtering for speed
  ps <- prune_taxa(taxa_sums(ps) > 5, ps)
  
  ##########################################################
  # CREATE REGION FOLDERS
  ##########################################################
  
  region_input_dir  <- file.path(input_root,  region_name)
  region_output_dir <- file.path(output_root, region_name)
  
  dir_create(region_input_dir)
  dir_create(region_output_dir)
  
  ##########################################################
  # EXPORT ASV SEQUENCES
  ##########################################################
  
  if (is.null(refseq(ps)))
    stop("No refseq slot found")
  
  dna <- refseq(ps)
  names(dna) <- taxa_names(ps)
  
  fasta_path <- file.path(region_input_dir, "ASV_sequences.fa")
  writeXStringSet(dna, fasta_path)
  
  ##########################################################
  # EXPORT FEATURE TABLE
  ##########################################################
  
  mat <- as(otu_table(ps), "matrix")
  if (!taxa_are_rows(ps)) mat <- t(mat)
  
  otu_table_path <- file.path(region_input_dir, "feature-table.tsv")
  
  write.table(mat,
              file = otu_table_path,
              sep = "\t",
              quote = FALSE,
              col.names = NA)
  
  ##########################################################
  # RUN BLAST (Ref99NR = faster + sufficient)
  ##########################################################
  
  runRefBlast2(
    path_to_otus = fasta_path,
    path_to_reference_data = path_to_reference_data,
    path_to_temp_folder = region_output_dir,
    database_mode = "Ref99NR",
    use_force = TRUE,
    num_threads = 12
  )
  
  ##########################################################
  # VERIFY BLAST
  ##########################################################
  
  blast_file <- file.path(region_output_dir, "ref_blast.txt")
  
  if (!file.exists(blast_file) || file.size(blast_file) == 0)
    stop("BLAST failed for ", region_name)
  
  ##########################################################
  # FUNCTIONAL PREDICTION
  ##########################################################
  
  makeFunctionalPrediction(
    path_to_otu_table = otu_table_path,
    path_to_reference_data = path_to_reference_data,
    path_to_temp_folder = region_output_dir,
    database_mode = "Ref99NR",
    normalize_by_copy_number = TRUE,
    min_identity_to_reference = 0.95,
    normalize_pathways = FALSE,
    write_counts = TRUE
  )
  
  ##########################################################
  # FUNCTIONAL REDUNDANCY INDEX (FRI)
  ##########################################################
  
  calculateFunctionalRedundancy(
    path_to_otu_table = otu_table_path,
    path_to_reference_data = path_to_reference_data,
    path_to_temp_folder = region_output_dir,
    database_mode = "Ref99NR",
    min_identity_to_reference = 0.95
  )
  
  message("Finished region: ", region_name)
}

############################################################
# RUN BOTH REGIONS
############################################################

run_tax4fun_region(
  "phyloseq_v3v4_asv_10reads_SiteRenamed.rds",
  "v3v4"
)

run_tax4fun_region(
  "phyloseq_v5v6_asv_10reads_SiteRenamed.rds",
  "v5v6"
)

message("✅ Tax4Fun2 + Functional Redundancy completed successfully.")
