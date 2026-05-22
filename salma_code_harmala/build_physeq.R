# =========================
# Load packages
# =========================
library(phyloseq)
library(Biostrings)
library(stringr)

# =========================
# Set path
# =========================
setwd("/home/bio/Genomics/dada2_github/salma_harmala/dada2/")
list.files()
# =========================
# Load data
# =========================
asv_counts <- read.table("ASV_table.cleaned.tsv",
                         sep = "\t", header = TRUE,
                         row.names = 1, check.names = FALSE)

taxonomy_raw <- read.table("final_taxonomy.tsv",
                           sep = "\t", header = TRUE,
                           row.names = 1, check.names = FALSE)

metadata <- read.table("metadata.csv",
                       sep = "\t", header = TRUE,
                       row.names = 1, check.names = FALSE)

asv_sequences <- readDNAStringSet("ASV_seqs.filtered.fasta")

# =========================
# FIX METADATA (CRITICAL)
# =========================
# =========================
# FIX METADATA (FINAL CLEAN)
# =========================

# Trim spaces
rownames(metadata) <- trimws(rownames(metadata))
colnames(metadata) <- trimws(colnames(metadata))

# ---- Standardize Year ----
colnames(metadata)[tolower(colnames(metadata)) == "year"] <- "Year"

if("Year" %in% colnames(metadata)){
  metadata$Year <- trimws(metadata$Year)
  metadata$Year <- gsub("Fisrt year", "First year", metadata$Year)
}

# ---- Standardize Compartment (ALL variants → Compartment) ----
colnames(metadata)[tolower(colnames(metadata)) %in% 
                     c("type", "compartement", "compartment")] <- "Compartment"

# Clean values
if("Compartment" %in% colnames(metadata)){
  metadata$Compartment <- trimws(metadata$Compartment)
}
# =========================
# Clean taxonomy
# =========================
taxonomy <- taxonomy_raw[, colnames(taxonomy_raw) != "source_db"]

# Fix concatenated taxonomy issue
taxonomy$Order <- gsub("([a-z])([A-Z])", "\\1;\\2", taxonomy$Order)

# =========================
# Clean names
# =========================
colnames(asv_counts) <- trimws(colnames(asv_counts))
colnames(asv_counts) <- sub("_F_filt\\.fastq$", "", colnames(asv_counts))
names(asv_sequences) <- str_replace(names(asv_sequences), "^>", "")

# =========================
# Match samples
# =========================
common_samples <- intersect(colnames(asv_counts), rownames(metadata))

cat("Matched samples:", length(common_samples), "\n")

if(length(common_samples) == 0){
  stop("❌ No matching samples between counts and metadata")
}

asv_counts <- asv_counts[, common_samples, drop = FALSE]
metadata   <- metadata[common_samples, , drop = FALSE]

# =========================
# Match taxa
# =========================
common_taxa <- intersect(rownames(asv_counts), rownames(taxonomy))

cat("Matched taxa:", length(common_taxa), "\n")

asv_counts <- asv_counts[common_taxa, , drop = FALSE]
taxonomy   <- taxonomy[common_taxa, , drop = FALSE]

# =========================
# Match sequences
# =========================
common_seqs <- intersect(rownames(asv_counts), names(asv_sequences))

cat("Matched sequences:", length(common_seqs), "\n")

asv_counts    <- asv_counts[common_seqs, , drop = FALSE]
taxonomy      <- taxonomy[common_seqs, , drop = FALSE]
asv_sequences <- asv_sequences[common_seqs]

# =========================
# Build phyloseq
# =========================
OTU  <- otu_table(as.matrix(asv_counts), taxa_are_rows = TRUE)
TAX  <- tax_table(as.matrix(taxonomy))
META <- sample_data(metadata)

physeq <- phyloseq(OTU, TAX,  META, refseq(asv_sequences))

# =========================
# OPTIONAL CLEANING
# =========================
# Remove chloroplast / mitochondria
if("Order" %in% colnames(taxonomy)){
  physeq <- subset_taxa(physeq, Order != "Chloroplast")
}

if("Family" %in% colnames(taxonomy)){
  physeq <- subset_taxa(physeq, Family != "Mitochondria")
}

# Remove NA phylum
if("Phylum" %in% colnames(taxonomy)){
  physeq <- subset_taxa(physeq, !is.na(Phylum))
}

# =========================
# Save
# =========================
saveRDS(physeq, "phyloseq_harmala.rds")

cat("✅ Phyloseq object successfully created and saved\n")

