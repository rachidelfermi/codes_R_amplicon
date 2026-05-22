#!/usr/bin/env Rscript
## ==========================================================
## Harmala — Beta Diversity (PCoA, Bray–Curtis)
## 1️⃣ Compartment effect
## 2️⃣ Year effect
## ==========================================================

suppressPackageStartupMessages({
  library(tidyverse)
  library(fs)
  library(phyloseq)
  library(vegan)
})

############################################################
# PATH
############################################################
path <- "~/Genomics/dada2_github/salma_harmala/dada2"
setwd(path)

ps <- readRDS("phyloseq_harmala.rds")

############################################################
# CLEAN DATA
############################################################
ps <- prune_samples(sample_sums(ps) > 1000, ps)
ps <- prune_taxa(taxa_sums(ps) > 0, ps)

betapath <- file.path(path, "..", "result_and_plot", "Beta_diversity", "PCoA_harmala")
dir_create(betapath)

############################################################
# METADATA CLEAN
############################################################
meta <- data.frame(sample_data(ps))

meta$Year <- trimws(meta$Year)
meta$Year <- gsub("Fisrt year", "First year", meta$Year)

meta$Compartment <- trimws(meta$Compartment)
meta$Compartment <- case_when(
  grepl("root", meta$Compartment, ignore.case = TRUE) ~ "Root",
  grepl("shoot", meta$Compartment, ignore.case = TRUE) ~ "Shoot",
  grepl("soil", meta$Compartment, ignore.case = TRUE) ~ "Soil",
  TRUE ~ NA_character_
)

sample_data(ps) <- meta

############################################################
# RELATIVE ABUNDANCE
############################################################
ps_rela <- transform_sample_counts(ps, function(x) x / sum(x))
ps_rela <- prune_samples(sample_sums(ps_rela) > 0, ps_rela)

############################################################
# DISTANCE + PCoA
############################################################
dist_obj <- phyloseq::distance(ps_rela, method = "bray")

pcoa_res <- cmdscale(dist_obj, k = 2, eig = TRUE)
points <- as.data.frame(pcoa_res$points)
colnames(points) <- c("PC1", "PC2")
eig <- pcoa_res$eig

meta <- data.frame(sample_data(ps_rela))
meta <- meta[match(rownames(points), rownames(meta)), , drop = FALSE]

points <- cbind(points, meta)

points$Year <- factor(points$Year)
points$Compartment <- factor(points$Compartment,
                             levels = c("Root","Shoot","Soil"))

############################################################
# COLORS
############################################################
comp_cols <- c(
  "Roots"  = "#0072B2",
  "Shoots" = "#009E73",
  "Soil"   = "#AF1C00"
)

year_cols <- c(
  "First year"  = "#E15759",
  "Second year" = "#8F78A7"
)

############################################################
# 1️⃣ PERMANOVA — COMPARTMENT
############################################################
perm_comp <- adonis2(dist_obj ~ Compartment, data = meta, permutations = 999)

write.csv(as.data.frame(perm_comp),
          file.path(betapath, "PERMANOVA_Compartment.csv"))

p_comp <- ggplot(points,
                 aes(PC1, PC2, color = Compartment)) +
  geom_point(size = 3.5, alpha = 0.9) +
  scale_color_manual(values = comp_cols) +
  labs(
    title = "Harmala PCoA — Compartment",
    subtitle = paste0("PERMANOVA: R² = ",
                      round(perm_comp$R2[1],3),
                      ", p = ",
                      signif(perm_comp$`Pr(>F)`[1],3)),
    x = paste0("PCoA 1 (", round(100*eig[1]/sum(eig),2), "%)"),
    y = paste0("PCoA 2 (", round(100*eig[2]/sum(eig),2), "%)")
  ) +
  theme_bw() +
  theme(
    panel.grid = element_blank(),
    plot.title = element_text(face="bold", size=15, hjust=0.5),
    axis.title = element_text(face="bold"),
    axis.text  = element_text(face="bold"),
    legend.title = element_text(face="bold")
  )
p_comp
ggsave(file.path(betapath,"PCoA_Compartment.png"),
       p_comp, width=8, height=6, dpi=300)

############################################################
# 2️⃣ PERMANOVA — YEAR
############################################################
perm_year <- adonis2(dist_obj ~ Year, data = meta, permutations = 999)

write.csv(as.data.frame(perm_year),
          file.path(betapath, "PERMANOVA_Year.csv"))

p_year <- ggplot(points,
                 aes(PC1, PC2,
                     color = Compartment,   # 🔥 changed
                     shape = Year)) +       # 🔥 changed
  
  geom_point(size = 3.2, alpha = 0.9) +
  
  scale_color_manual(values = comp_cols) +   # 🔥 use compartment colors
  
  scale_shape_manual(values = c(16,17)) +    # 🔥 2 shapes for years
  
  labs(
    title = "Harmala PCoA — Year",
    subtitle = paste0("PERMANOVA: R² = ",
                      round(perm_year$R2[1],3),
                      ", p = ",
                      signif(perm_year$`Pr(>F)`[1],3)),
    x = paste0("PCoA 1 (", round(100*eig[1]/sum(eig),2), "%)"),
    y = paste0("PCoA 2 (", round(100*eig[2]/sum(eig),2), "%)"),
    color = "Compartment",
    shape = "Year"
  ) +
  
  theme_bw() +
  theme(
    panel.grid = element_blank(),
    plot.title = element_text(face="bold", size=15, hjust=0.5),
    axis.title = element_text(face="bold"),
    axis.text  = element_text(face="bold"),
    legend.title = element_text(face="bold")
  )

p_year

ggsave(file.path(betapath,"PCoA_Year.png"),
       p_year, width=9, height=7, dpi=300)
############################################################
message("✅ Beta diversity analysis DONE → ", betapath)
