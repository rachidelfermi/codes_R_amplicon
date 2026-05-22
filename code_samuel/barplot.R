#!/usr/bin/env Rscript

suppressPackageStartupMessages({
  library(phyloseq)
  library(ggplot2)
  library(microbiome)
  library(dplyr)
  library(tidyr)
  library(fs)
  library(forcats)
})

############################################################
# PARAMETERS
############################################################
path      <- "/home/bio/Genomics/dada2_github/bulbul/samuel"
ps_file   <- "phyloseq_genus_res_merged_SiteRenamed.rds"
tax_level <- "Genus"
TOP_N     <- 20

############################################################
# PATHS
############################################################
outdir <- file.path(path,
                    "result_and_plot",
                    "Base_diversity",
                    "composition_plot_Grara_2x2")
dir_create(outdir)

############################################################
# LOAD PHYLOSEQ
############################################################
setwd(path)
ps <- readRDS(ps_file)

# Subset Grara
ps <- subset_samples(ps, Ecosystem == "Grara")
ps <- prune_samples(sample_sums(ps) > 200, ps)
ps <- prune_taxa(taxa_sums(ps) > 0, ps)
unique(sample_data(ps)$Sample_type)
############################################################
# RELATIVE ABUNDANCE + TAX AGGLOMERATION
############################################################
ps_rel <- microbiome::transform(ps, "compositional")
ps_glm <- tax_glom(ps_rel, taxrank = tax_level, NArm = TRUE)

g <- psmelt(ps_glm) %>%
  as_tibble() %>%
  mutate(
    Site        = factor(Site),
    Plant_type  = factor(Plant_type),
    Sample_type = factor(Sample_type),
    !!tax_level := as.character(.data[[tax_level]])
  )

############################################################
# SELECT TOP TAXA
############################################################
taxa_totals <- g %>%
  group_by(!!sym(tax_level)) %>%
  summarise(total = sum(Abundance, na.rm = TRUE), .groups = "drop") %>%
  arrange(desc(total))

top_taxa <- head(taxa_totals[[tax_level]], TOP_N)

g <- g %>%
  mutate(
    taxon_plot = if_else(.data[[tax_level]] %in% top_taxa,
                         .data[[tax_level]],
                         "Others"),
    taxon_plot = factor(taxon_plot,
                        levels = c(top_taxa, "Others"))
  )

############################################################
# AGGREGATE — SAMPLE_TYPE LEVEL
############################################################
df_sample <- g %>%
  group_by(Site, Sample_type, taxon_plot) %>%
  summarise(rel_abund = mean(Abundance, na.rm = TRUE),
            .groups = "drop") %>%
  group_by(Site, Sample_type) %>%
  mutate(rel_abund = rel_abund / sum(rel_abund)) %>%
  ungroup() %>%
  mutate(Group = Sample_type,
         Level = "Sample_type")

############################################################
# AGGREGATE — PLANT_TYPE LEVEL
############################################################
df_plant <- g %>%
  group_by(Site, Plant_type, taxon_plot) %>%
  summarise(rel_abund = mean(Abundance, na.rm = TRUE),
            .groups = "drop") %>%
  group_by(Site, Plant_type) %>%
  mutate(rel_abund = rel_abund / sum(rel_abund)) %>%
  ungroup() %>%
  mutate(Group = Plant_type,
         Level = "Plant_type")

############################################################
# COMBINE BOTH LEVELS
############################################################
df_combined <- bind_rows(df_sample, df_plant)

df_combined$Level <- factor(df_combined$Level,
                            levels = c("Sample_type","Plant_type"))

############################################################
# COLOR PALETTE
############################################################
############################################################
# IMPROVED DISTINCT PALETTE (Top 20 + Others)
############################################################

base_cols <- c(
  "#E31A1C",  # 1. Strong Red
  "#1F78B4",  # 2. Strong Blue
  "#33A02C",  # 3. Strong Green
  "#FF7F00",  # 4. Vivid Orange
  "#6A3D9A",  # 5. Deep Purple
  "#1B9E77",  # 6. Teal
  "#E7298A",  # 7. Vibrant Pink
  "#E6AB02",  # 8. Mustard Yellow
  "#17BECF",  # 9. Cyan
  "#D95F02",  # 10. Burnt Orange
  "#66A61E",  # 11. Olive Green
  "#A6761D",  # 12. Dark Brown
  "#666666",  # 13. Dark Grey
  "#F781BF",  # 14. Light Pink
  "#A6CEE3",  # 15. Light Sky Blue
  "#A6D854",  # 16. Lime Green
  "#FDBF6F",  # 17. Light Orange
  "#CAB2D6",  # 18. Lavender
  "#FB9A99",  # 19. Salmon / Light Red
  "#B2DF8A",  # 20. Light Green
  "#8DA0CB",  # 21. Soft Periwinkle
  "#E5C494",  # 22. Tan / Sand
  "#FFD92F",  # 23. Warm Yellow
  "#66C2A5",  # 24. Mint
  "#FC8D62",  # 25. Peach
  "#7570B3",  # 26. Muted Purple
  "#377EB8",  # 27. Medium Blue
  "#A65628",  # 28. Red-Brown
  "#B3B3B3",  # 29. Light Grey
  "#984EA3"   # 30. Vivid Purple
)


pal <- setNames(
  base_cols[seq_len(min(length(base_cols),
                        length(levels(df_combined$taxon_plot))))],
  levels(df_combined$taxon_plot)[seq_len(min(length(base_cols),
                                             length(levels(df_combined$taxon_plot))))]
)

# Force Others to neutral grey
pal["Others"] <- "#D9D9D9"
############################################################
# 2 × 2 MATRIX PLOT
############################################################

p <- ggplot(df_combined,
            aes(x = Group,
                y = rel_abund,
                fill = taxon_plot)) +
  geom_bar(stat = "identity", width = 0.9) +
  facet_grid(Site ~ Level,
             scales = "free_x",
             space  = "free_x") +
  scale_fill_manual(values = pal,
                    name = tax_level,
                    drop = FALSE) +
  labs(title = "Grara — Top Genera Composition",
       x = "Group",
       y = "Relative abundance") +
  theme_bw() +
  theme(
    panel.grid = element_blank(),
    strip.text = element_text(face = "bold", size = 13),
    plot.title = element_text(hjust = 0.5,
                              face = "bold",
                              size = 16),
    axis.title = element_text(face = "bold", size = 14),
    axis.text.x = element_text(angle = 45,
                               hjust = 1,
                               face = "bold",
                               size = 11),
    axis.text.y = element_text(face = "bold",
                               size = 11),
    legend.title = element_text(face = "bold")
  ) +
  coord_cartesian(ylim = c(0, 1))

print(p)

############################################################
# SAVE OUTPUTS
############################################################
fname_base <- file.path(outdir,
                        paste0("comp_Grara_2x2_", tax_level))

ggsave(paste0(fname_base, ".png"),
       p, width = 12, height = 7, dpi = 300)

ggsave(paste0(fname_base, ".svg"),
       p, width = 12, height = 7)

saveRDS(p, paste0(fname_base, ".rds"))

write.csv(df_combined,
          paste0(fname_base, "_aggregated.csv"),
          row.names = FALSE)

message("Saved to: ", outdir)
