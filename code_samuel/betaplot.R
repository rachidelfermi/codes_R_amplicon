#!/usr/bin/env Rscript
## ==========================================================
## Grara — Beta Diversity (PCoA, Bray–Curtis)
## 1️⃣ Site effect
## 2️⃣ Plant_type effect
## 3️⃣ Sample_type effect
## Separate PERMANOVA for each
## Strong distinct color palette
## ==========================================================

suppressPackageStartupMessages({
  library(tidyverse)
  library(fs)
  library(phyloseq)
  library(vegan)
})

## ---------------- Paths ---------------- ##
path <- "/home/bio/Genomics/dada2_github/bulbul/samuel"
setwd(path)

ps <- readRDS("phyloseq_genus_res_merged_SiteRenamed.rds")

## ---------------- Subset Grara ---------------- ##
ps <- subset_samples(ps, Ecosystem == "Grara")
ps <- prune_samples(sample_sums(ps) > 1000, ps)
ps <- prune_taxa(taxa_sums(ps) > 0, ps)

betapath <- file.path(path, "result_and_plot", "Beta_diversity", "PCoA_Grara")
dir_create(betapath)

## ---------------- Relative abundance ---------------- ##
ps_rela <- transform_sample_counts(ps, function(x) x / sum(x))
ps_rela <- prune_samples(sample_sums(ps_rela) > 0, ps_rela)

## ---------------- Distance & PCoA ---------------- ##
dist_obj <- phyloseq::distance(ps_rela, method = "bray")

pcoa_res <- cmdscale(dist_obj, k = 2, eig = TRUE)
points <- as.data.frame(pcoa_res$points)
colnames(points) <- c("PC1", "PC2")
eig <- pcoa_res$eig

meta <- data.frame(sample_data(ps_rela))
meta <- meta[match(rownames(points), rownames(meta)), , drop = FALSE]

points <- cbind(points, meta)

points$Site        <- factor(points$Site)
points$Plant_type  <- factor(points$Plant_type)
points$Sample_type <- factor(points$Sample_type)

############################################################
# DISTINCT 4-COLOR PALETTE (OKABE–ITO)
############################################################

distinct4 <- c(
  "#0072B2",  # blue
  "#FF7F00",  # orange
  "#009E73",  # green
  "#E31A1C"   # purple
)

############################################################
# 1️⃣ PERMANOVA — SITE
############################################################

perm_site <- adonis2(dist_obj ~ Site, data = meta, permutations = 999)
write.csv(as.data.frame(perm_site),
          file.path(betapath, "PERMANOVA_Site.csv"))

site_cols <- c(
  levels(points$Site)[1] = "#0072B2",
  levels(points$Site)[2] = "#D55E00"
)

p_site <- ggplot(points,
                 aes(PC1, PC2, color = Site)) +
  geom_point(size = 3.5, alpha = 0.9) +
  scale_color_manual(values = site_cols) +
  labs(
    title = "Grara PCoA — Site",
    subtitle = paste0("PERMANOVA: R² = ",
                      round(perm_site$R2[1],3),
                      ", p = ",
                      signif(perm_site$`Pr(>F)`[1],3)),
    x = paste0("PCoA 1 (", round(100*eig[1]/sum(eig),2), "%)"),
    y = paste0("PCoA 2 (", round(100*eig[2]/sum(eig),2), "%)")
  ) +
  theme_bw() +
  theme(
    panel.grid = element_blank(),
    plot.title = element_text(face="bold", size=15, hjust=0.5),
    axis.title = element_text(face="bold"),
    legend.title = element_text(face="bold")
  )

ggsave(file.path(betapath,"PCoA_Site.png"),
       p_site, width=8, height=6, dpi=300)

############################################################
# 2️⃣ PERMANOVA — PLANT_TYPE
############################################################

perm_plant <- adonis2(dist_obj ~ Plant_type, data = meta, permutations = 999)
write.csv(as.data.frame(perm_plant),
          file.path(betapath, "PERMANOVA_PlantType.csv"))

plant_levels <- levels(points$Plant_type)
plant_cols <- setNames(distinct4[seq_along(plant_levels)], plant_levels)

p_plant <- ggplot(points,
                  aes(PC1, PC2,
                      color = Plant_type,
                      shape = Site)) +
  geom_point(size = 3.2, alpha = 0.9) +
  scale_color_manual(values = plant_cols) +
  scale_shape_manual(values = c(16,17)) +
  labs(
    title = "Grara PCoA — Plant_type",
    subtitle = paste0("PERMANOVA: R² = ",
                      round(perm_plant$R2[1],3),
                      ", p = ",
                      signif(perm_plant$`Pr(>F)`[1],3)),
    x = paste0("PCoA 1 (", round(100*eig[1]/sum(eig),2), "%)"),
    y = paste0("PCoA 2 (", round(100*eig[2]/sum(eig),2), "%)"),
    color = "Plant_type",
    shape = "Site"
  ) +
  theme_bw() +
  theme(
    panel.grid = element_blank(),
    plot.title = element_text(face="bold", size=15, hjust=0.5),
    axis.title = element_text(face="bold"),
    legend.title = element_text(face="bold")
  )

ggsave(file.path(betapath,"PCoA_PlantType.png"),
       p_plant, width=9, height=7, dpi=300)

############################################################
# 3️⃣ PERMANOVA — SAMPLE_TYPE
############################################################

perm_sample <- adonis2(dist_obj ~ Sample_type, data = meta, permutations = 999)
write.csv(as.data.frame(perm_sample),
          file.path(betapath, "PERMANOVA_SampleType.csv"))

sample_levels <- levels(points$Sample_type)
sample_cols <- setNames(distinct4[seq_along(sample_levels)], sample_levels)

p_sample <- ggplot(points,
                   aes(PC1, PC2,
                       color = Sample_type,
                       shape = Site)) +
  geom_point(size = 3.2, alpha = 0.9) +
  scale_color_manual(values = sample_cols) +
  scale_shape_manual(values = c(16,17)) +
  labs(
    title = "Grara PCoA — Sample_type",
    subtitle = paste0("PERMANOVA: R² = ",
                      round(perm_sample$R2[1],3),
                      ", p = ",
                      signif(perm_sample$`Pr(>F)`[1],3)),
    x = paste0("PCoA 1 (", round(100*eig[1]/sum(eig),2), "%)"),
    y = paste0("PCoA 2 (", round(100*eig[2]/sum(eig),2), "%)"),
    color = "Sample_type",
    shape = "Site"
  ) +
  theme_bw() +
  theme(
    panel.grid = element_blank(),
    plot.title = element_text(face="bold", size=15, hjust=0.5),
    axis.title = element_text(face="bold"),
    legend.title = element_text(face="bold")
  )

ggsave(file.path(betapath,"PCoA_SampleType.png"),
       p_sample, width=9, height=7, dpi=300)

message("✅ All updated PCoA plots and PERMANOVA results saved in: ", betapath)
