############################################################
# Differential Feature Analysis (DFA)
# Site2 – Dynamic Group Comparison
# Methods: LEfSe + edgeR
############################################################


############################################################
# 1️⃣ Load Required Packages
############################################################
library(phyloseq)
library(microbiomeMarker)
library(MASS)
library(ggplot2)
library(fs)
library(dplyr)
library(tibble)
library(ComplexHeatmap)


############################################################
# 2️⃣ Set Working Directory & Load Data
############################################################
base_path <- "/home/bio/Genomics/dada2_github/bulbul/samuel"
setwd(base_path)

ps <- readRDS("phyloseq_genus_res_merged_SiteRenamed.rds")

# Subset ecosystem and site
ps <- subset_samples(ps, Ecosystem == "Grara")
ps <- subset_samples(ps, Site == "Site1")

ps <- prune_taxa(taxa_sums(ps) > 0, ps)
ps <- prune_samples(sample_sums(ps) > 200, ps)


############################################################
# 3️⃣ Aggregate to Genus Level
############################################################
ps_genus <- tax_glom(ps, taxrank = "Genus")

tax_df <- as.data.frame(tax_table(ps_genus))
tax_df$Genus <- as.character(tax_df$Genus)
tax_df$Genus[is.na(tax_df$Genus) | tax_df$Genus == ""] <- "Unclassified"
tax_table(ps_genus)[, "Genus"] <- tax_df$Genus

ps_genus <- prune_taxa(taxa_sums(ps_genus) > 10, ps_genus)


############################################################
# 4️⃣ Define Group Variable (CHANGE HERE ONLY)
############################################################
group <- "Plant_type"   # <-- change to any metadata column if needed

sample_data(ps_genus)[[group]] <- 
  as.factor(sample_data(ps_genus)[[group]])

# Prevalence filtering (>1%)
ps_filtered <- prune_taxa(
  (apply(otu_table(ps_genus), 1, function(x)
    sum(x > 0)) / nsamples(ps_genus)) > 0.01,
  ps_genus
)


############################################################
# 5️⃣ Output Directory (Dynamic)
############################################################
out_path <- file.path(base_path,
                      "result_and_plot",
                      "DFA",
                      paste0("lefse_Site1_", group))
dir_create(out_path)


############################################################
# 6️⃣ Run LEfSe
############################################################
lefse_result <- run_lefse(
  ps_filtered,
  group = group,
  norm = "CPM",
  kw_cutoff = 0.05,
  wilcoxon_cutoff = 0.05,
  lda_cutoff = 4
)

lefse_table <- marker_table(lefse_result)

saveRDS(lefse_table,
        file = file.path(out_path,
                         paste0(group, "_lefse_table.rds")))

write.csv(as_tibble(lefse_table),
          file.path(out_path,
                    paste0(group, "_lefse_table.csv")),
          row.names = FALSE)


############################################################
# 7️⃣ Keep Top 30 LEfSe Features
############################################################
marker_df <- data.frame(lefse_result@marker_table)
class(marker_df) <- "data.frame"

marker_filtered <- marker_df %>%
  arrange(desc(abs(ef_lda))) %>%
  slice_head(n = 30)

class(marker_filtered) <- c("marker_table", "data.frame")
lefse_result@marker_table <- marker_filtered


############################################################
# 8️⃣ Run edgeR
############################################################
edger_result <- run_edger(
  ps_filtered,
  group = group,
  pvalue_cutoff = 0.05,
  p_adjust = "fdr"
)

edge_table <- marker_table(edger_result)

saveRDS(edge_table,
        file = file.path(out_path,
                         paste0(group, "_edge_table.rds")))

write.csv(as_tibble(edge_table),
          file.path(out_path,
                    paste0(group, "_edge_table.csv")),
          row.names = FALSE)


############################################################
# 9️⃣ Abundance Plot
############################################################
p_abd <- plot_abundance(lefse_result, group = group)

ggsave(file.path(out_path,
                 paste0(group, "_plot_abundance.png")),
       p_abd, width = 9, height = 6,
       units = "in", dpi = 600)

ggsave(file.path(out_path,
                 paste0(group, "_plot_abundance.pdf")),
       p_abd, width = 9, height = 6,
       units = "in")


############################################################
# 🔟 Heatmap
############################################################
p_heat <- plot_heatmap(
  edger_result,
  transform = "log10p",
  max_label_len = 30,
  group = group
)

png(file.path(out_path,
              paste0(group, "_plot_heatmap.png")),
    width = 13, height = 12,
    units = "in", res = 600)
draw(p_heat, heatmap_legend_side = "right")
dev.off()

pdf(file.path(out_path,
              paste0(group, "_plot_heatmap.pdf")),
    width = 13, height = 12)
draw(p_heat, heatmap_legend_side = "right")
dev.off()


############################################################
# 1️⃣1️⃣ LEfSe LDA Bar & Dot
############################################################
p_bar <- plot_ef_bar(lefse_result)
p_dot <- plot_ef_dot(lefse_result)

ggsave(file.path(out_path,
                 paste0(group, "_plot_ef_bar.png")),
       p_bar, width = 9, height = 6,
       units = "in", dpi = 600)

ggsave(file.path(out_path,
                 paste0(group, "_plot_ef_bar.pdf")),
       p_bar, width = 9, height = 6,
       units = "in")

ggsave(file.path(out_path,
                 paste0(group, "_plot_ef_dot.png")),
       p_dot, width = 8, height = 6,
       units = "in", dpi = 600)

ggsave(file.path(out_path,
                 paste0(group, "_plot_ef_dot.pdf")),
       p_dot, width = 8, height = 6,
       units = "in")


############################################################
# 1️⃣2️⃣ Cladogram
############################################################
color_length <- length(unique(lefse_result@marker_table$enrich_group))

palette <- c("#1A9641", "#D7191C", "#2C7BB6", "#F29F05")
selected_colors <- palette[1:color_length]

p_clado <- plot_cladogram(
  lefse_result,
  clade_label_level = 5,
  color = selected_colors,
  only_marker = TRUE
)

ggsave(file.path(out_path,
                 paste0(group, "_plot_cladogram.png")),
       p_clado, width = 15, height = 10,
       units = "in", dpi = 600)

ggsave(file.path(out_path,
                 paste0(group, "_plot_cladogram.pdf")),
       p_clado, width = 15, height = 10,
       units = "in")
