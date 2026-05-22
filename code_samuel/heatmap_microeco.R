#!/usr/bin/env Rscript

suppressPackageStartupMessages({
  library(phyloseq)
  library(microbiome)
  library(microeco)
  library(ggplot2)
  library(dplyr)
  library(fs)
  library(ggh4x)
})

############################################################
# PARAMETERS
############################################################
TAX_LEVEL  <- "Genus"
NTAXA_SHOW <- 40
dpi_use    <- 300

base_dir <- "/home/bio/Genomics/dada2_github/bulbul/samuel"
setwd(base_dir)

ps_file <- "phyloseq_genus_res_merged_SiteRenamed.rds"

out_dir <- file.path(base_dir,
                     "result_and_plot",
                     "heatmap_fixed_headers")
dir_create(out_dir)

############################################################
# LOAD DATA
############################################################
ps <- readRDS(ps_file)

ps <- subset_samples(ps, Ecosystem == "Grara")
ps <- prune_samples(sample_sums(ps) > 0, ps)
ps <- prune_taxa(taxa_sums(ps) > 0, ps)

# Agglomerate
ps <- tax_glom(ps, taxrank = TAX_LEVEL, NArm = FALSE)

gen_vec <- as.character(tax_table(ps)[, TAX_LEVEL])
gen_vec[is.na(gen_vec) | gen_vec == ""] <- "Unclassified"
gen_vec <- make.unique(gen_vec)
taxa_names(ps) <- gen_vec

ps <- microbiome::transform(ps, "compositional")

############################################################
# BUILD HEATMAP FUNCTION (FIXED HEADERS)
############################################################
build_heatmap_fixed <- function(ps_obj, group_col, title_text){
  
  mt <- file2meco::phyloseq2meco(ps_obj)
  
  t1 <- trans_abund$new(
    dataset = mt,
    taxrank = TAX_LEVEL,
    ntaxa   = NTAXA_SHOW
  )
  
  p <- t1$plot_heatmap(
    facet = "Site",
    xtext_keep = FALSE,
    withmargin = FALSE,
    plot_breaks = c(0.001, 0.01, 0.1, 1)
  ) +
    theme(axis.text.y = element_text(face = "italic"))
  
  ##########################################################
  # 🔥 FIXED FACET STRUCTURE
  ##########################################################
  
  p2 <- p +
    ggh4x::facet_nested(
      cols = vars(Site, !!sym(group_col)),
      scales = "free_x",
      space  = "fixed",   # prevents compression
      labeller = labeller(
        .cols = label_wrap_gen(width = 12)  # wraps "Bulk soil"
      )
    ) +
    theme(
      strip.placement    = "outside",
      strip.background.x = element_rect(fill = "grey95", colour = NA),
      strip.text.x       = element_text(
        size = 11,
        face = "bold",
        margin = margin(6,6,6,6)
      ),
      axis.text.x        = element_blank(),
      axis.ticks.x       = element_blank(),
      plot.title         = element_text(
        face = "bold",
        hjust = 0.5,
        size = 14
      )
    ) +
    labs(title = title_text)
  
  return(p2)
}

############################################################
# HEATMAP 1 — SAMPLE TYPE
############################################################
message("Building Sample_type heatmap...")

p_sample <- build_heatmap_fixed(ps,
                                "Sample_type",
                                "Genus Relative Abundance")

ggsave(file.path(out_dir, "Heatmap_Site_by_SampleType.jpg"),
       p_sample, width = 18, height = 8, dpi = dpi_use)

saveRDS(p_sample,
        file.path(out_dir, "Heatmap_Site_by_SampleType.rds"))

############################################################
# HEATMAP 2 — PLANT TYPE
############################################################
message("Building Plant_type heatmap...")

p_plant <- build_heatmap_fixed(ps,
                               "Plant_type",
                               "Genus Relative Abundance")

ggsave(file.path(out_dir, "Heatmap_Site_by_PlantType.jpg"),
       p_plant, width = 18, height = 8, dpi = dpi_use)

saveRDS(p_plant,
        file.path(out_dir, "Heatmap_Site_by_PlantType.rds"))

############################################################
# COMBINED
############################################################
combined <- p_sample / p_plant

ggsave(file.path(out_dir, "Heatmap_Combined.jpg"),
       combined, width = 18, height = 14, dpi = dpi_use)

saveRDS(combined,
        file.path(out_dir, "Heatmap_Combined.rds"))

print(combined)

message("✅ Heatmaps generated with properly wrapped headers.")