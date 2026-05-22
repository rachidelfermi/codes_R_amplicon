#!/usr/bin/env Rscript
############################################################
## INDICATOR SPECIES — HARMALA (YEAR + COMPARTMENT)
############################################################

suppressPackageStartupMessages({
  library(phyloseq)
  library(indicspecies)
  library(tidyverse)
  library(ggplot2)
  library(fs)
  library(patchwork)
})

############################################################
# PARAMETERS
############################################################
TAX_LEVEL <- "Genus"
TOP_N     <- 30
P_CUTOFF  <- 0.05

YEAR <- "First year"

base_path <- "/home/bio/Genomics/dada2_github/salma_harmala/ITS/results"
setwd(path)

ps_file <- "phyloseq_harmala.rds"

out_base <- file.path(path,
                      "..",
                      "result_and_plot",
                      "indicator_output_harmala")
dir_create(out_base)

############################################################
# FIXED COLORS (BIOLOGICAL MEANING)
############################################################
compartment_colors <- c(
  "Roots"  = "#0072B2",
  "Shoots" = "#009E73",
  "Soil"  = "#AF1C00" )

year_colors <- c(
  "First year"  = "#E69F00",
  "Second year" = "#56B4E9"
)

############################################################
# LOAD PHYLOSEQ
############################################################
message("Reading phyloseq...")
ps_all <- readRDS(ps_file)

meta <- data.frame(sample_data(ps_all))
meta$Year <- trimws(meta$Year)
meta$Year <- gsub("Fisrt year", "First year", meta$Year)
meta$Compartment <- trimws(meta$Compartment)
meta <- meta[meta$Compartment != "Seeds", ]
sample_data(ps_all) <- meta

ps_all <- prune_samples(sample_sums(ps_all) > 0, ps_all)
ps_all <- prune_taxa(taxa_sums(ps_all) > 0, ps_all)

############################################################
# FORCE GENUS
############################################################
force_genus_taxa <- function(ps_obj){
  ps_obj <- tax_glom(ps_obj, taxrank = TAX_LEVEL, NArm = FALSE)
  
  gen_vec <- as.character(tax_table(ps_obj)[, TAX_LEVEL])
  gen_vec[is.na(gen_vec) | gen_vec == ""] <- "Unclassified"
  taxa_names(ps_obj) <- make.unique(gen_vec)
  
  return(ps_obj)
}

############################################################
# GENERIC INDICATOR FUNCTION (UPDATED COLORS)
############################################################
run_indicator_generic <- function(ps_obj, group_col, save_dir, title_label){
  
  dir_create(save_dir)
  
  ps_tax <- force_genus_taxa(ps_obj)
  
  meta <- as(sample_data(ps_tax), "data.frame")
  groups <- factor(meta[[group_col]])
  
  if(length(unique(groups)) < 2){
    message("⚠ Only one group detected for ", group_col)
    return(NULL)
  }
  
  asv_tab <- t(otu_table(ps_tax))
  
  set.seed(123)
  ind <- multipatt(
    asv_tab,
    groups,
    func    = "IndVal.g",
    duleg   = TRUE,
    control = how(nperm = 999)
  )
  
  ind_df <- as.data.frame(ind$sign)
  ind_df$Genus <- rownames(ind_df)
  
  write.csv(ind_df,
            file.path(save_dir,
                      paste0("indicator_FULL_", group_col, ".csv")),
            row.names = FALSE)
  
  ind_df <- ind_df %>%
    mutate(padj = p.adjust(p.value, method = "BH")) %>%
    filter(padj <= P_CUTOFF)
  
  if(nrow(ind_df) == 0){
    message("⚠ No significant indicators for ", group_col)
    return(NULL)
  }
  
  ind_df <- ind_df %>%
    mutate(
      Group = levels(groups)[index],
      logP  = -log10(padj)
    ) %>%
    arrange(desc(stat)) %>%
    slice_head(n = TOP_N)
  
  write.csv(ind_df,
            file.path(save_dir,
                      paste0("indicator_", group_col, ".csv")),
            row.names = FALSE)
  
  ind_df$Genus <- factor(ind_df$Genus,
                         levels = rev(unique(ind_df$Genus)))
  
  ############################################################
  # 🔥 COLOR LOGIC (SMART)
  ############################################################
  if(group_col == "Compartment"){
    pal <- compartment_colors
  } else if(group_col == "Year"){
    pal <- year_colors
  } else {
    # fallback (rare case)
    groups_unique <- unique(ind_df$Group)
    pal <- setNames(RColorBrewer::brewer.pal(length(groups_unique), "Set2"),
                    groups_unique)
  }
  
  ############################################################
  # PLOT
  ############################################################
  ############################################################
  # NATURE-STYLE INDICATOR PLOT
  ############################################################
  
  p <- ggplot(ind_df,
              aes(x = stat,
                  y = Genus,
                  color = Group,
                  size = logP)) +
    
    ##########################################################
  # POINTS
  ##########################################################
  geom_point(
    alpha = 0.9
  ) +
    
    ##########################################################
  # COLORS
  ##########################################################
  scale_color_manual(values = pal) +
    
    ##########################################################
  # SIZE
  ##########################################################
  scale_size_continuous(
    range = c(4, 9)   # 🔥 slightly larger points
  ) +
    
    ##########################################################
  # LABELS
  ##########################################################
  labs(
    title = title_label,
    x = "IndVal",
    y = "Genus"
  ) +
    
    ##########################################################
  # THEME
  ##########################################################
  theme_bw() +
    
    theme(
      
      ########################################################
      # AXIS TITLES
      ########################################################
      axis.title = element_text(
        face = "bold.italic",
        size = 16,
        colour = "black"
      ),
      
      ########################################################
      # Y AXIS TEXT
      ########################################################
      axis.text.y = element_text(
        face = "bold.italic",
        size = 11,
        colour = "black"
      ),
      
      ########################################################
      # X AXIS TEXT
      ########################################################
      axis.text.x = element_text(
        face = "bold.italic",
        size = 11,
        colour = "black"
      ),
      
      ########################################################
      # PLOT TITLE
      ########################################################
      plot.title = element_text(
        face = "bold",
        size = 18,
        colour = "black",
        hjust = 0.5
      ),
      
      ########################################################
      # LEGEND
      ########################################################
      legend.title = element_text(
        face = "bold",
        size = 14,
        colour = "black"
      ),
      
      legend.text = element_text(
        face = "bold",
        size = 12,
        colour = "black"
      ),
      
      ########################################################
      # CLEAN PANEL
      ########################################################
      panel.grid = element_blank(),
      
      panel.border = element_rect(
        colour = "black",
        linewidth = 1
      ),
      
      axis.line = element_line(
        colour = "black",
        linewidth = 0.9
      )
    )
  print(p)
  
  ggsave(file.path(save_dir,
                   paste0("indicator_", group_col, ".png")),
         p, width = 9, height = 7, dpi = 300)
  
  saveRDS(p,
          file.path(save_dir,
                    paste0("indicator_", group_col, ".rds")))
  
  return(p)
}

############################################################
# 1️⃣ INDICATOR — COMPARTMENT (WITHIN YEAR)
############################################################
message("=========== COMPARTMENT INDICATOR (", YEAR, ")===========")

ps_year <- subset_samples(ps_all, Year == YEAR)

year_dir <- file.path(out_base, paste0("Year_", gsub(" ", "_", YEAR)))
dir_create(year_dir)

p_comp <- run_indicator_generic(ps_year,
                                "Compartment",
                                year_dir,
                                paste("Indicator — Compartment —", YEAR))

############################################################
# 2️⃣ GLOBAL YEAR INDICATOR
############################################################
# message("=========== YEAR INDICATOR ===========")
# 
# year_global_dir <- file.path(out_base, "Year_Comparison")
# 
# p_year <- run_indicator_generic(ps_all,
#                                 "Year",
#                                 year_global_dir,
#                                 "First vs Second Year")

message("✅ Indicator analysis completed.")