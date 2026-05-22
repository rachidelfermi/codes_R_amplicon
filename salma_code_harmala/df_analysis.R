###################################################################
#   FULL LEFSE + edgeR + DESEQ2 ANALYSIS PIPELINE
#   ✔ Consistent output paths
#   ✔ Dynamic plot heights
#   ✔ LEfSe, edgeR, DESeq2
###################################################################

suppressPackageStartupMessages({
  library(phyloseq)
  library(microbiomeMarker)
  library(DESeq2)
  library(dplyr)
  library(RColorBrewer)
  library(ComplexHeatmap)
  library(ggplot2)
})

###############################################################
# 0. DIRECTORIES
###############################################################
base_dir <- "/home/bio/Genomics/dada2_github/hassan_ianani/parkinson/meta_analysis"
setwd(base_dir)

# MAIN OUTPUT FOLDERS (clean & consistent)
dir.create("result_and_plot/manual_country", recursive = TRUE, showWarnings = FALSE)
dir.create("result_and_plot/manual_global", recursive = TRUE, showWarnings = FALSE)


###############################################################
# 1. LOAD DATA (Gut only)
###############################################################
ps1 <- readRDS("physeq_obj_PRK.rds")
ps <- subset_samples(ps1, Origin == "Gut")
ps <- prune_samples(sample_sums(ps) > 0, ps)

# clean taxonomy
valid_ranks <- c("Kingdom","Phylum","Class","Order","Family","Genus","Species")
tax <- as.data.frame(tax_table(ps))
extra_cols <- setdiff(colnames(tax), valid_ranks)

if (length(extra_cols) > 0) {
  message("⚙ Removing non-rank taxonomy columns: ", paste(extra_cols, collapse=", "))
  tax <- tax[, valid_ranks[valid_ranks %in% colnames(tax)], drop = FALSE]
  tax_table(ps) <- as.matrix(tax)
}

ps_gut <- ps


###############################################################
# 2. SELECT COUNTRY
###############################################################
country_of_interest <- "South Korea" # "USA" "Germany" "Helsinki" "China" "Italy" "Canada" "South Korea"

output_dir <- file.path("result_and_plot/manual_country", country_of_interest)
dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)

sample_data(ps)$Group <- factor(sample_data(ps)$Condition)

cat("\n=== ANALYSING COUNTRY:", country_of_interest, "===\n\n")

###############################################################
# 3. SUBSET COUNTRY
###############################################################
ps_ct <- subset_samples(ps, Country == country_of_interest)
ps_ct <- prune_samples(sample_sums(ps_ct) > 200, ps_ct)
ps_ct <- prune_taxa(taxa_sums(ps_ct) > 0, ps_ct)

cat("Samples:", nsamples(ps_ct), "Taxa:", ntaxa(ps_ct), "\n\n")

###############################################################
# 4. REGION COVARIATE
###############################################################
meta_ct <- as(sample_data(ps_ct), "data.frame")
regions <- unique(meta_ct$Region)
use_region <- (length(regions) >= 2)

if (use_region) {
  cat("→ Using REGION as covariate\n")
} else {
  cat("→ No REGION covariate\n")
}

###############################################################
# 5. FILTERING + GENUS AGGLOMERATION
###############################################################
ps_glom <- tax_glom(ps_ct, taxrank = "Genus")

# fix Genus names
tax <- tax_table(ps_glom)
g <- as.character(tax[,"Genus"])
g[is.na(g) | g == ""] <- "Unclassified"
tax[,"Genus"] <- g
tax_table(ps_glom) <- tax

# abundance filter
ps_glom <- prune_taxa(taxa_sums(ps_glom) > 10, ps_glom)

# prevalence filter
prev <- apply(otu_table(ps_glom), 1, function(x) sum(x>0)/nsamples(ps_glom))
ps_filt <- prune_taxa(prev > 0.01, ps_glom)

sample_data(ps_filt)$Group <- factor(sample_data(ps_filt)$Condition)

###############################################################
# 6. LEfSe ANALYSIS
###############################################################
cat("\n=== RUNNING LEFSE ===\n")

lefse_res <- run_lefse(
  ps_filt,
  group="Group",
  norm="CPM",
  kw_cutoff=0.05,
  wilcoxon_cutoff=0.05,
  lda_cutoff=4
)

lefse_table <- marker_table(lefse_res)
saveRDS(lefse_table, file.path(output_dir, "lefse_table.rds"))

# ---- LEfSe PLOTS (FIXED HEIGHTS) ----

# Abundance
p_abund <- plot_abundance(lefse_res, group="Group")
ggsave(file.path(output_dir,"lefse_plot_abundance.pdf"), p_abund,
       width=9, height=10)
ggsave(file.path(output_dir,"lefse_plot_abundance.jpeg"), p_abund,
       width=9, height=10, dpi=300)

# Barplot
p_bar <- plot_ef_bar(lefse_res)
ggsave(file.path(output_dir,"lefse_plot_ef_bar.pdf"), p_bar,
       width=9, height=10)
ggsave(file.path(output_dir,"lefse_plot_ef_bar.jpeg"), p_bar,
       width=9, height=10, dpi=300)

# Dotplot
p_dot <- plot_ef_dot(lefse_res)
ggsave(file.path(output_dir,"lefse_plot_ef_dot.pdf"), p_dot,
       width=8, height=8)
ggsave(file.path(output_dir,"lefse_plot_ef_dot.jpeg"), p_dot,
       width=8, height=8, dpi=300)

# Cladogram
k <- length(unique(lefse_table$enrich_group))
palette <- c('darkgreen','red','blue','#4DAF4A','#984EA3','#FF7F00',
             '#FFFF33','#A65628','#F781BF')
selected_colors <- palette[1:k]

p_clado <- plot_cladogram(lefse_res,
                          clade_label_level=5,
                          color=selected_colors,
                          only_marker=TRUE)

ggsave(file.path(output_dir,"lefse_plot_cladogram.pdf"), p_clado,
       width=15, height=12)
ggsave(file.path(output_dir,"lefse_plot_cladogram.jpeg"), p_clado,
       width=15, height=12, dpi=300)
cat("\n=== RUNNING edgeR ===\n")

edger_res <- run_edger(
  ps_filt,
  group="Group",
  pvalue_cutoff=0.05,
  p_adjust="fdr"
)

edge_table <- marker_table(edger_res)

# ---- edgeR PLOTS (FIXED HEIGHTS) ----

# Heatmap
p_heat <- plot_heatmap(edger_res,
                       transform="log10p",
                       max_label_len=30,
                       group="Group")

# PDF
pdf(file.path(output_dir,"edger_plot_heatmap.pdf"),
    width=10, height=20)
draw(p_heat)
dev.off()

# JPEG
jpeg(file.path(output_dir,"edger_plot_heatmap.jpeg"),
     width=1500, height=2000, res=200)
draw(p_heat)
dev.off()

# Bar plot
p_bar_e <- plot_ef_bar(edger_res)
ggsave(file.path(output_dir,"edger_plot_ef_bar.pdf"), p_bar_e,
       width=8, height=10)
ggsave(file.path(output_dir,"edger_plot_ef_bar.jpeg"), p_bar_e,
       width=8, height=10, dpi=300)

# Abundance
p_abd_e <- plot_abundance(edger_res, group="Group")
ggsave(file.path(output_dir,"edger_plot_abundance.pdf"), p_abd_e,
       width=8, height=10)
ggsave(file.path(output_dir,"edger_plot_abundance.jpeg"), p_abd_e,
       width=8, height=10, dpi=300)

