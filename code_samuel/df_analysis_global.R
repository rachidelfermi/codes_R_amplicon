cat("\n\n============================\n")
cat("🌎 RUNNING GLOBAL ANALYSIS\n")
cat("============================\n\n")

global_dir <- "result_and_plot/manual_global"
dir.create(global_dir, showWarnings = FALSE, recursive = TRUE)

# -----------------------------
# 0. Remove empty samples
# -----------------------------
ps <- readRDS("physeq_obj_PRK.rds")
# clean taxonomy
valid_ranks <- c("Kingdom","Phylum","Class","Order","Family","Genus","Species")
tax <- as.data.frame(tax_table(ps))
extra_cols <- setdiff(colnames(tax), valid_ranks)

if (length(extra_cols) > 0) {
  message("⚙ Removing non-rank taxonomy columns: ", paste(extra_cols, collapse=", "))
  tax <- tax[, valid_ranks[valid_ranks %in% colnames(tax)], drop = FALSE]
  tax_table(ps) <- as.matrix(tax)
}



ps_global <- subset_samples(ps, Origin == "Gut")
 
ps_global <- prune_samples(sample_sums(ps_global) > 200, ps_global)

sample_data(ps_global)$Country <- factor(sample_data(ps_global)$Country)

# -----------------------------
# 1. Agglomerate to Genus
# -----------------------------
ps_glob_glom <- tax_glom(ps_global, taxrank="Genus")

# Fix NA Genus names
tax <- tax_table(ps_glob_glom)
vals <- as.character(tax[,"Genus"])
vals[is.na(vals) | vals==""] <- "Unclassified"
tax[,"Genus"] <- vals
tax_table(ps_glob_glom) <- tax

# -----------------------------
# 2. Filters
# -----------------------------
ps_glob_glom <- prune_taxa(taxa_sums(ps_glob_glom) > 10, ps_glob_glom)
prev <- apply(otu_table(ps_glob_glom),1,function(x) sum(x>0)/nsamples(ps_glob_glom))
ps_glob_filt <- prune_taxa(prev > 0.01, ps_glob_glom)

sample_data(ps_glob_filt)$Group <- factor(sample_data(ps_glob_filt)$Condition)

cat("Global: samples =", nsamples(ps_glob_filt),
    "taxa =", ntaxa(ps_glob_filt), "\n")

# -----------------------------
# 3. Global model design
# -----------------------------
design_glob <- model.matrix(~ Country + Region + Group,
                            data=as(sample_data(ps_glob_filt),"data.frame"))

###################################################################
# 4. GLOBAL LEfSe (ORIGINAL STYLE)
###################################################################
cat("\n=== GLOBAL LEFSE ===\n")

lefse_glob <- run_lefse(
  ps_glob_filt,
  group="Group",
  norm="CPM",
  kw_cutoff=0.05,
  wilcoxon_cutoff=0.05,
  lda_cutoff=4
)

lefse_glob_table <- marker_table(lefse_glob)
saveRDS(lefse_glob_table, file.path(global_dir,"lefse_global_table.rds"))

# Abundance
p_abd <- plot_abundance(lefse_glob, group="Group")
ggsave(file.path(global_dir,"lefse_global_plot_abundance.pdf"), p_abd, width=9, height=11)
ggsave(file.path(global_dir,"lefse_global_plot_abundance.jpeg"), p_abd, width=9, height=11)

# LDA bar plot
p_bar <- plot_ef_bar(lefse_glob)
ggsave(file.path(global_dir,"lefse_global_plot_ef_bar.pdf"), p_bar, width=9, height=11)
ggsave(file.path(global_dir,"lefse_global_plot_ef_bar.jpeg"), p_bar, width=9, height=11)

# LDA dot plot
p_dot <- plot_ef_dot(lefse_glob)
ggsave(file.path(global_dir,"lefse_global_plot_ef_dot.pdf"), p_dot, width=8, height=9)
ggsave(file.path(global_dir,"lefse_global_plot_ef_dot.jpeg"), p_dot, width=8, height=9)

# Cladogram
k <- length(unique(lefse_glob_table$enrich_group))
palette <- c('darkgreen','red','blue','#4DAF4A','#984EA3','#FF7F00',
             '#FFFF33','#A65628','#F781BF')
sel_cols <- palette[1:k]

p_clado <- plot_cladogram(
  lefse_glob,
  clade_label_level=5,
  color=sel_cols,
  only_marker=TRUE
)
ggsave(file.path(global_dir,"lefse_global_plot_cladogram.pdf"), p_clado, width=15, height=10)
ggsave(file.path(global_dir,"lefse_global_plot_cladogram.jpeg"), p_clado, width=15, height=10)



###################################################################
# 5. GLOBAL edgeR (ORIGINAL STYLE)
###################################################################
cat("\n=== GLOBAL edgeR ===\n")

edger_glob <- run_edger(
  ps_glob_filt,
  group="Group",
  design=design_glob,
  pvalue_cutoff=0.05,
  p_adjust="fdr"
)

edger_glob_table <- marker_table(edger_glob)
saveRDS(edger_glob_table, file.path(global_dir,"edger_global_table.rds"))

# Heatmap
p_heat <- plot_heatmap(edger_glob, transform="log10p", max_label_len=30, group="Group")
pdf(file.path(global_dir,"edger_global_plot_heatmap.pdf"), width=7, height=8)
draw(p_heat, heatmap_legend_side="right")
dev.off()
jpeg(file.path(global_dir,"edger_global_plot_heatmap.jpeg"), width=700, height=900)
draw(p_heat, heatmap_legend_side="right")
dev.off()

# edgeR barplot
p_bar_e <- plot_ef_bar(edger_glob)
ggsave(file.path(global_dir,"edger_global_plot_ef_bar.pdf"), p_bar_e, width=8, height=9)
ggsave(file.path(global_dir,"edger_global_plot_ef_bar.jpeg"), p_bar_e, width=8, height=9)

# edgeR abundance
p_abd_e <- plot_abundance(edger_glob, group="Group")
ggsave(file.path(global_dir,"edger_global_plot_abundance.pdf"), p_abd_e, width=9, height=11)
ggsave(file.path(global_dir,"edger_global_plot_abundance.jpeg"), p_abd_e, width=9, height=11)



###################################################################
# 6. GLOBAL DESeq2 (ORIGINAL STYLE)
###################################################################
cat("\n=== GLOBAL DESeq2 ===\n")

dds_glob <- phyloseq_to_deseq2(ps_glob_filt, ~ Country + Region + Group)
dds_glob <- estimateSizeFactors(dds_glob, type="poscounts")
dds_glob <- DESeq(dds_glob, quiet=TRUE)

res_glob <- results(dds_glob, contrast=c("Group","Pd","Control"))

write.csv(as.data.frame(res_glob), file.path(global_dir,"deseq2_global_table.csv"))

# MA plot
pdf(file.path(global_dir,"deseq2_global_MAplot.pdf"), width=8, height=6)
plotMA(res_glob)
dev.off()

# Volcano
res_glob$log10padj <- -log10(res_glob$padj)
pdf(file.path(global_dir,"deseq2_global_volcano.pdf"), width=8, height=6)
plot(res_glob$log2FoldChange, res_glob$log10padj,
     pch=20,
     col=ifelse(res_glob$padj < 0.05,"red","grey"),
     xlab="log2 Fold Change",
     ylab="-log10 adjusted p")
abline(h=-log10(0.05), col="blue", lty=2)
dev.off()
