#!/usr/bin/env Rscript

suppressPackageStartupMessages({
  library(tidyverse)
  library(phyloseq)
  library(vegan)
  library(ggpubr)
  library(rstatix)
  library(multcompView)
  library(fs)
})

############################################################
# PATH
############################################################
path <- "~/Genomics/dada2_github/salma_harmala/dada2"
setwd(path)

outdir <- file.path("..", "result_and_plot", "alpha_harmala")
dir_create(outdir)

############################################################
# LOAD DATA
############################################################
ps <- readRDS("phyloseq_harmala.rds")
ps <- prune_samples(sample_sums(ps) > 0, ps)

meta <- data.frame(sample_data(ps))
meta$SampleID <- rownames(meta)

############################################################
# CLEAN METADATA
############################################################
meta$Year <- trimws(meta$Year)
meta$Year <- gsub("Fisrt year", "First year", meta$Year)

meta$Compartment <- trimws(meta$Compartment)

meta$Compartment <- case_when(
  grepl("root", meta$Compartment, ignore.case = TRUE) ~ "Root",
  grepl("shoot", meta$Compartment, ignore.case = TRUE) ~ "Shoot",
  grepl("soil", meta$Compartment, ignore.case = TRUE) ~ "Soil",
  TRUE ~ NA_character_
)

meta <- meta %>% filter(!is.na(Compartment))

############################################################
# ALPHA FUNCTION
############################################################
alpha_from_ps <- function(ps_obj) {
  mat <- as(otu_table(ps_obj), "matrix")
  if (taxa_are_rows(ps_obj)) mat <- t(mat)
  
  Shannon <- vegan::diversity(mat, "shannon")
  Simpson <- vegan::diversity(mat, "simpson")
  Inv_Simpson <- vegan::diversity(mat, "invsimpson")
  est <- vegan::estimateR(mat)
  
  data.frame(
    SampleID = rownames(mat),
    Shannon,
    Simpson,
    Inv_Simpson,
    Richness = est[1,],
    Chao1 = est[2,],
    ACE = est[4,]
  )
}

############################################################
# BUILD TABLE
############################################################
alpha_df <- alpha_from_ps(ps)
df <- left_join(alpha_df, meta, by = "SampleID")

############################################################
# METRICS
############################################################
metrics <- c("Shannon","Simpson","Inv_Simpson","Richness","Chao1","ACE")

############################################################
# LOOP
############################################################
for(metric in metrics){
  
  cat("Processing:", metric, "\n")
  
  dat <- df %>%
    select(Compartment, Year, value = all_of(metric)) %>%
    filter(!is.na(value))
  
  dat$Compartment <- factor(dat$Compartment, levels = c("Root","Shoot","Soil"))
  
  ##########################################################
  # LETTERS (within each Year)
  ##########################################################
  
  letters_df <- dat %>%
    group_by(Year) %>%
    do({
      res <- dunn_test(., value ~ Compartment, p.adjust.method = "BH")
      
      pvals <- res$p.adj
      names(pvals) <- paste(res$group1, res$group2, sep = "-")
      
      letters <- multcompLetters(pvals)$Letters
      
      data.frame(
        Compartment = names(letters),
        Letters = letters
      )
    }) %>%
    ungroup()
  
  ##########################################################
  # POSITION LETTERS
  ##########################################################
  
  y_pos <- dat %>%
    group_by(Year, Compartment) %>%
    summarise(y = max(value, na.rm = TRUE), .groups = "drop")
  
  letters_df <- left_join(letters_df, y_pos, by = c("Year","Compartment"))
  
  letters_df$y <- letters_df$y * 1.05
  
  ##########################################################
  # PLOT
  ##########################################################
  
  pd <- position_dodge(width = 0.8)
  
  p <- ggplot(dat, aes(x = Year, y = value, fill = Compartment)) +
    
    geom_boxplot(position = pd, width = 0.7, outlier.shape = NA) +
    
    geom_jitter(aes(color = Compartment),
                position = position_jitterdodge(jitter.width = 0.15,
                                                dodge.width = 0.8),
                alpha = 0.6,
                size = 1.8) +
    
    geom_text(
      data = letters_df,
      aes(x = Year, y = y, label = Letters, group = Compartment),
      position = position_dodge(width = 0.8),
      size = 5,
      fontface = "bold"
    ) +
    
    theme_bw(base_size = 14) +
    
    labs(
      title = paste("Harmala —", metric),
      y = metric,
      x = NULL
    ) +
    
    scale_fill_manual(values = c(
      "Root"  = "#4E79A7",
      "Shoot" = "#F28E2B",
      "Soil"  = "#59A14F"
    )) +
    
    scale_color_manual(values = c(
      "Root"  = "#4E79A7",
      "Shoot" = "#F28E2B",
      "Soil"  = "#59A14F"
    ))
  p <- p +
    theme_bw(base_size = 14) +
    theme(
      axis.title = element_text(face = "bold"),
      axis.text  = element_text(face = "bold")
    )
  print(p)
  
  ##########################################################
  # SAVE (optional)
  ##########################################################
  ggsave(
    file.path(outdir, paste0("alpha_", metric, ".png")),
    p,
    width = 9,
    height = 6,
    dpi = 300
  )
}

cat("DONE ✅\n")