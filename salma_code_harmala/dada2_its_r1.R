rm(list=ls())

suppressPackageStartupMessages({
  library(readr)
  library(dada2)
  library(BiocParallel)
})
register(MulticoreParam(4))
path <- "/home/bio/Genomics/dada2_github/salma_harmala/ITS"
setwd(path)

# =========================================================
# FILES (R1 ONLY)
# =========================================================
fnFs <- sort(list.files(path, pattern="_L001_R1_001.fastq", full.names = TRUE))

sample.names <- sapply(strsplit(basename(fnFs), "_L001"), `[`, 1)

# Quality check
plotQualityProfile(fnFs[1:3])

# =========================================================
# OUTPUT DIR
# =========================================================
dir.create("filtered", showWarnings = FALSE)
dir.create("results", showWarnings = FALSE)

filtFs <- file.path(path, "filtered", paste0(sample.names, "_F_filt.fastq.gz"))

# =========================================================
# FILTERING (OPTIMIZED)
# =========================================================
out <- filterAndTrim(
  fnFs, filtFs,
  truncLen = 220,
  minLen   = 50,
  maxN     = 0,
  maxEE    = 4,
  truncQ   = 2,
  rm.phix  = TRUE,
  compress = TRUE,
  multithread = TRUE
)

# Inspect filtering
out <- as.data.frame(out)
out$ratio <- out$reads.out / out$reads.in
print(head(out))
print(mean(out$ratio))

# =========================================================
# ERROR LEARNING
# =========================================================
errF <- learnErrors(filtFs, multithread=TRUE)
plotErrors(errF, nominalQ=TRUE)

# =========================================================
# DEREPLICATION + DADA
# =========================================================
if (!file.exists("results/dadaFs.RData")) {
  dadaFs <- dada(filtFs, err=errF, multithread=TRUE)
  save(dadaFs, file = "results/dadaFs.RData")
} else {
  load("results/dadaFs.RData")
}

# =========================================================
# SEQUENCE TABLE (NO MERGING)
# =========================================================
if (!file.exists("results/seqtab.RData")) {
  seqtab <- makeSequenceTable(dadaFs)
  save(seqtab, file = "results/seqtab.RData")
} else {
  load("results/seqtab.RData")
}

print(dim(seqtab))
table(nchar(getSequences(seqtab)))

# =========================================================
# REMOVE CHIMERAS
# =========================================================
if (!file.exists("results/seqtab.nochim.RData")) {
  seqtab.nochim <- removeBimeraDenovo(seqtab,
                                      method="consensus",
                                      multithread=TRUE,
                                      verbose=TRUE)
  save(seqtab.nochim, file = "results/seqtab.nochim.RData")
} else {
  load("results/seqtab.nochim.RData")
}

print(dim(seqtab.nochim))
print(sum(seqtab.nochim)/sum(seqtab))

# =========================================================
# EXPORT ASV TABLE
# =========================================================
asv_tab <- t(seqtab.nochim)
write.table(asv_tab,
            "results/ASVs_counts.csv",
            sep="\t", quote=FALSE, col.names=NA)

# =========================================================
# TRACKING TABLE (SIMPLIFIED)
# =========================================================
getN <- function(x) sum(getUniques(x))

summary_tab <- data.frame(
  row.names = sample.names,
  input     = out$reads.in,
  filtered  = out$reads.out,
  dada      = sapply(dadaFs, getN),
  nonchim   = rowSums(seqtab.nochim),
  final_perc_reads_retained =
    round(rowSums(seqtab.nochim)/out$reads.in * 100, 1)
)

write.table(summary_tab,
            "results/read-count-tracking.tsv",
            quote=FALSE, sep="\t", col.names=NA)

print(summary_tab)

# =========================================================
# TAXONOMY
# =========================================================
if (!file.exists("results/taxa_unite.RData")) {
  taxa <- assignTaxonomy(
    seqtab.nochim,
    "~/Genomics/dada2_github/silva/sh_general_release_dynamic_19.02.2025.fasta",
    multithread=TRUE
  )
  save(taxa, file = "results/taxa_unite.RData")
} else {
  load("results/taxa_unite.RData")
}


# =========================================================
# BUILD ASV FASTA + INDEX
# =========================================================
asv_seqs <- colnames(seqtab.nochim)
asv_headers <- paste0(">ASV_", seq_along(asv_seqs))

asv_fasta <- c(rbind(asv_headers, asv_seqs))
write(asv_fasta, "results/ASVs.fa")

# Mapping table
df <- data.frame(
  ASV = gsub(">", "", asv_headers),
  index = asv_seqs,
  stringsAsFactors = FALSE
)
asv_tab <- t(seqtab.nochim)
row.names(asv_tab) <- df$ASV

write.table(
  asv_tab,
  "results/ASVs_counts.csv",
  sep = "\t",
  quote = FALSE,
  col.names = NA
)
# Convert taxonomy to dataframe
taxa_df <- as.data.frame(taxa)
taxa_df$index <- rownames(taxa_df)

# Merge ASV names with taxonomy
merged_taxa <- merge(df, taxa_df, by = "index")

# Order ASV_1, ASV_2, ...
merged_taxa$ASV_num <- as.integer(sub("ASV_", "", merged_taxa$ASV))
merged_taxa <- merged_taxa[order(merged_taxa$ASV_num), ]
merged_taxa$ASV_num <- NULL

# Reorder columns (ASV first)
merged_taxa <- merged_taxa[, c("ASV", colnames(taxa))]

# Save
write.table(
  merged_taxa,
  "results/ASVs_taxonomy.csv",
  sep = "\t",
  quote = FALSE,
  row.names = FALSE
)

