#!/usr/bin/env Rscript
############################################################
# Differential Feature Analysis (DFA)
# HARMALA — YEAR + COMPARTMENT
############################################################

############################################################
# 1️⃣ Load Packages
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
# 2️⃣ PARAMETERS
############################################################
YEAR <- "Second year"   # 🔥 change manually
group <- "Compartment"

base_path <- "/home/bio/Genomics/dada2_github/salma_harmala/dada2"
setwd(base_path)

###############################################s#############
# 3️⃣ LOAD DATA
############################################################
ps <- readRDS("phyloseq_harmala.rds")

# ---- clean metadata
meta <- data.frame(sample_data(ps))
meta$Year <- trimws(meta$Year)
meta$Year <- gsub("Second year", "Second year", meta$Year)
meta <- meta[meta$Compartment != "Seeds", ]
meta$Compartment <- trimws(meta$Compartment)
sample_data(ps) <- meta

# ---- subset YEAR
ps <- subset_samples(ps, Year == YEAR)

# ---- filtering (UNCHANGED LOGIC)
ps <- prune_taxa(taxa_sums(ps) > 0, ps)
ps <- prune_samples(sample_sums(ps) > 1000, ps)

############################################################
# 4️⃣ GENUS LEVEL (FIXED + ROBUST)
############################################################
ps_genus <- tax_glom(ps, taxrank = "Genus")

tax_df <- as.data.frame(tax_table(ps_genus))

tax_df$Genus <- as.character(tax_df$Genus)
tax_df$Genus <- trimws(tax_df$Genus)

# replace NA / empty
tax_df$Genus[is.na(tax_df$Genus) | tax_df$Genus == ""] <- "Unclassified"

# ⚠️ KEEP original names (no g__ removal)

# 🔥 ONLY FIX: enforce uniqueness
tax_df$Genus <- make.unique(tax_df$Genus)

# assign back
tax_table(ps_genus)[, "Genus"] <- tax_df$Genus
taxa_names(ps_genus) <- tax_df$Genus

# abundance filter
ps_genus <- prune_taxa(taxa_sums(ps_genus) > 10, ps_genus)

############################################################
# 5️⃣ GROUP VARIABLE
############################################################
sample_data(ps_genus)[[group]] <-
  as.factor(sample_data(ps_genus)[[group]])

############################################################
# PREVALENCE FILTER (safe)
############################################################
otu_mat <- as(otu_table(ps_genus), "matrix")

if (!taxa_are_rows(ps_genus)) {
  otu_mat <- t(otu_mat)
}

prev <- apply(otu_mat, 1, function(x) sum(x > 0) / nsamples(ps_genus))

ps_filtered <- prune_taxa(prev > 0.01, ps_genus)

############################################################
# 6️⃣ OUTPUT PATH
############################################################
out_path <- file.path(base_path,
                      "..",
                      "result_and_plot",
                      "DFA",
                      paste0("lefse_", gsub(" ", "_", YEAR), "_", group))
dir_create(out_path)

############################################################
# 7️⃣ LEfSe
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
                         paste0(group, "_", YEAR, "_lefse_table.rds")))

write.csv(as_tibble(lefse_table),
          file.path(out_path,
                    paste0(group, "_", YEAR, "_lefse_table.csv")),
          row.names = FALSE)

############################################################
# 8️⃣ TOP 30 FEATURES
############################################################
marker_df <- data.frame(lefse_result@marker_table)

marker_filtered <- marker_df %>%
  arrange(desc(abs(ef_lda))) %>%
  slice_head(n = 30)

class(marker_filtered) <- c("marker_table", "data.frame")
lefse_result@marker_table <- marker_filtered

############################################################
# 9️⃣ edgeR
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
                         paste0(group, "_", YEAR, "_edge_table.rds")))

write.csv(as_tibble(edge_table),
          file.path(out_path,
                    paste0(group, "_", YEAR, "_edge_table.csv")),
          row.names = FALSE)

############################################################
# 🔟 ABUNDANCE
############################################################
p_abd <- plot_abundance(lefse_result, group = group) +
  ggtitle(paste("LEfSe abundance —", YEAR))

ggsave(file.path(out_path,
                 paste0(group, "_", YEAR, "_abundance.png")),
       p_abd, width = 9, height = 6, dpi = 600)

############################################################
# 1️⃣1️⃣ HEATMAP
############################################################
edge_df <- data.frame(edger_result@marker_table)

edge_top30 <- edge_df %>%
  dplyr::arrange(padj) %>%
  dplyr::slice_head(n = 30)

# 🔥 convert back to marker_table
class(edge_top30) <- c("marker_table", "data.frame")

# assign back
edger_result@marker_table <- edge_top30

p_heat <- plot_heatmap(
  edger_result,
  transform = "log10p",
  max_label_len = 200,
  group = group
)

png(file.path(out_path,
              paste0(group, "_", YEAR, "_heatmap.png")),
    width = 10, height = 8, units = "in", res = 600)
draw(
  p_heat
)
dev.off()


############################################################
# 1️⃣2️⃣ LDA PLOTS
############################################################
p_bar <- plot_ef_bar(lefse_result) +
  ggtitle(paste("LDA bar —", YEAR)) +
  scale_fill_manual(values = c(
    "Roots"  = "#0072B2",
    "Shoots" = "#009E73",
    "Soil"   = "#AF1C00"
  ))

p_dot <- plot_ef_dot(lefse_result) +
  ggtitle(paste("LDA dot —", YEAR)) +
  scale_color_manual(values = c(
    "Roots"  = "#0072B2",
    "Shoots" = "#009E73",
    "Soil"   = "#AF1C00"
  ))
ggsave(file.path(out_path,
                 paste0(group, "_", YEAR, "_ef_bar.png")),
       p_bar, width = 9, height = 6, dpi = 600)

ggsave(file.path(out_path,
                 paste0(group, "_", YEAR, "_ef_dot.png")),
       p_dot, width = 8, height = 6, dpi = 600)

############################################################
# 1️⃣3️⃣ CLADOGRAM
############################################################
color_length <- length(unique(lefse_result@marker_table$enrich_group))

palette <- c("#0072B2", "#009E73", "#AF1C00", "#F29F05")
selected_colors <- palette[1:color_length]

p_clado <- plot_cladogram(
  lefse_result,
  clade_label_level = 5,
  color = selected_colors,
  only_marker = TRUE
) +
  ggtitle(paste("Cladogram —", YEAR)) +
  
  theme(
    
    ########################################################
    # LEGEND TITLE ("label")
    ########################################################
    legend.title = element_text(
      face = "bold",
      size = 18
    ),
    
    ########################################################
    # LEGEND TEXT (GENUS NAMES)
    ########################################################
    legend.text = element_text(
      face = "bold.italic",
      size = 16
    ),
    
    ########################################################
    # PLOT TITLE
    ########################################################
    plot.title = element_text(
      face = "bold",
      hjust = 0.5,
      size = 22
    )
  ) +
  
  ##########################################################
# ROOTS / SHOOTS / SOIL LEGEND
##########################################################
guides(
  color = guide_legend(
    title.theme = element_text(
      face = "bold",
      size = 18
    ),
    
    label.theme = element_text(
      face = "bold",
      size = 16
    )
  )
)

ggsave(file.path(out_path,
                 paste0(group, "_", YEAR, "_cladogram.png")),
       p_clado, width = 15, height = 10, dpi = 600)

message("✅ DFA completed for ", YEAR)

