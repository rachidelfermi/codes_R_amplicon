############################################################
# CORRELATION HEATMAP — HARMALA (FINAL CLEAN VERSION)
############################################################

rm(list = ls())
log_msg <- function(...) cat("[LOG]", ..., "\n")

############################################################
## LIBRARIES
############################################################
suppressPackageStartupMessages({
  library(phyloseq)
  library(tidyverse)
  library(Hmisc)
  library(pheatmap)
  library(fs)
})

############################################################
## PATHS
############################################################
base_path <- "/home/bio/Genomics/dada2_github/salma_harmala/ITS/results"
setwd(base_path)

ps_file  <- "phyloseq_harmala.rds"
env_file <- "/home/bio/Genomics/dada2_github/salma_harmala/dada2/Metadata soil ITS.csv"

out_dir <- file.path(base_path, "..", "result_and_plot", "genus_env_heatmap")
dir_create(out_dir)

############################################################
## LOAD PHYLOSEQ + 🔥 FIX IDS EARLY
############################################################
ps <- readRDS(ps_file)

# 🔥 IMPORTANT: unify IDs here
sample_names(ps) <- sub(".*_", "", sample_names(ps))

log_msg("Loaded phyloseq:", nsamples(ps), "samples,", ntaxa(ps), "taxa")

############################################################
## CLEAN METADATA
############################################################
meta <- data.frame(sample_data(ps))
meta$Year <- trimws(meta$Year)
meta$Year <- gsub("Fisrt year", "First year", meta$Year)
meta$Compartment <- trimws(meta$Compartment)

sample_data(ps) <- meta

############################################################
## KEEP SOIL ONLY
############################################################
ps <- subset_samples(ps, Compartment == "Soil")
ps <- prune_samples(sample_sums(ps) > 0, ps)
ps <- prune_taxa(taxa_sums(ps) > 0, ps)

log_msg("After Soil filter:", nsamples(ps), "samples,", ntaxa(ps), "taxa")

############################################################
## AGGREGATE TO GENUS
############################################################
ps_genus <- tax_glom(ps, taxrank = "Genus")

genus_names <- as.character(tax_table(ps_genus)[,"Genus"])
genus_names <- gsub("^g__", "", genus_names)
genus_names[is.na(genus_names) | genus_names == ""] <- "Unclassified"

taxa_names(ps_genus) <- make.unique(genus_names)

ps_genus <- prune_taxa(taxa_sums(ps_genus) > 0, ps_genus)
ps_genus <- prune_samples(sample_sums(ps_genus) > 0, ps_genus)

log_msg("After genus aggregation:", nsamples(ps_genus), "samples,", ntaxa(ps_genus), "taxa")

############################################################
## RELATIVE ABUNDANCE
############################################################
ps_rel <- transform_sample_counts(ps_genus, function(x){
  if(sum(x) == 0) return(rep(0, length(x)))
  x / sum(x)
})

############################################################
## SELECT TOP GENERA
############################################################
topN <- 30

otu_mat <- as(otu_table(ps_rel), "matrix")
if(!taxa_are_rows(ps_rel)) otu_mat <- t(otu_mat)

taxa_abund <- rowSums(otu_mat)
names(taxa_abund) <- taxa_names(ps_genus)

taxa_abund <- taxa_abund[!is.na(names(taxa_abund)) & taxa_abund > 0]
taxa_abund <- sort(taxa_abund, decreasing = TRUE)

top_taxa <- names(taxa_abund)[1:min(topN, length(taxa_abund))]

log_msg("Selected top taxa:", length(top_taxa))

ps_top <- prune_taxa(top_taxa, ps_rel)

############################################################
## FINAL OTU MATRIX (SXXX IDs)
############################################################
otu_mat <- as.data.frame(otu_table(ps_top))
if (taxa_are_rows(ps_top)) otu_mat <- t(otu_mat)

# Ensure rownames are clean SXXX
rownames(otu_mat) <- sub(".*_", "", rownames(otu_mat))

log_msg("Final OTU matrix:", dim(otu_mat))

############################################################
## LOAD ENV DATA
############################################################
env_data <- read.delim(env_file,
                       header = TRUE,
                       stringsAsFactors = FALSE,
                       check.names = FALSE,
                       sep = "\t")

env_data[env_data == "< LQ"] <- NA
colnames(env_data) <- trimws(colnames(env_data))

env_data$ID_clean <- sub(".*_", "", trimws(env_data$ID))
rownames(env_data) <- env_data$ID_clean

log_msg("Env loaded:", dim(env_data))

############################################################
## MATCH DATASETS (🔥 CORRECT WAY)
############################################################
common_ids <- intersect(rownames(otu_mat), rownames(env_data))

log_msg("Matching samples:", length(common_ids))

if(length(common_ids) < 5){
  stop("❌ Too few matching samples")
}

otu_mat  <- otu_mat[common_ids, ]
env_data <- env_data[common_ids, ]

############################################################
## ENV NUMERIC
############################################################
############################################################
## ENV NUMERIC (COMPATIBLE VERSION)
############################################################

env_numeric <- env_data %>%
  dplyr::select(where(is.numeric))

# Remove columns with all NA
env_numeric <- env_numeric[, colSums(!is.na(env_numeric)) > 0]

log_msg("Env variables:", ncol(env_numeric))

############################################################
## CORRELATION
############################################################

# Combine matrices
combined <- cbind(otu_mat, env_numeric)

# Compute correlation
cor_res <- rcorr(as.matrix(combined), type = "spearman")

# Extract names
genus_names <- colnames(otu_mat)
env_names   <- colnames(env_numeric)

# Extract correct block
cor_mat <- cor_res$r[genus_names, env_names]
p_mat   <- cor_res$P[genus_names, env_names]

# Keep rows that are NOT all NA
valid_rows <- apply(cor_mat, 1, function(x) !all(is.na(x)))

cor_mat <- cor_mat[valid_rows, ]
p_mat   <- p_mat[valid_rows, ]

log_msg("Removed NA-only genera:", sum(!valid_rows))
log_msg("Remaining genera:", nrow(cor_mat))
log_msg("Correlation matrix:", dim(cor_mat))
############################################################
## HEATMAP
############################################################
png(file.path(out_dir, "Genus_Env_Correlation.png"),
    width = 1400, height = 1200, res = 150)

pheatmap(
  cor_mat,
  color = colorRampPalette(c("#2166AC", "white", "#B2182B"))(100),
  display_numbers = ifelse(p_mat < 0.05, "*", ""),
  fontsize_number = 10,
  border_color = NA,
  main = "ITS Soil — Genus vs Soil Variables"
)

dev.off()

log_msg("✅ DONE")
