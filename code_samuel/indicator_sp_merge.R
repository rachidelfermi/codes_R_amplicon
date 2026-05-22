#!/usr/bin/env Rscript
############################################################
## INDICATOR SPECIES — MERGED GENUS (WITH GLOBAL SITE TEST)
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
TOP_N     <- 15
P_CUTOFF  <- 0.5   # exploratory

path <- "/home/bio/Genomics/dada2_github/bulbul/samuel"
setwd(path)

ps_file <- "phyloseq_genus_res_merged_SiteRenamed.rds"

out_base <- file.path(path,
                      "result_and_plot",
                      "indicator_output_merged_genus")
dir_create(out_base)

############################################################
# COLORS
############################################################
base_cols <- c(
  "#E7298A","#E6AB02","#1F78B4","#B2DF8A",
  "#FB9A99","#FDBF6F","#33A02C","#E31A1C"
)

############################################################
# LOAD MERGED PHYLOSEQ
############################################################
message("Reading merged genus phyloseq...")
ps_all <- readRDS(ps_file)
ps_all <- subset_samples(ps_all, Ecosystem == "Grara")
ps_all <- prune_samples(sample_sums(ps_all) > 0, ps_all)
ps_all <- prune_taxa(taxa_sums(ps_all) > 0, ps_all)

############################################################
# FORCE GENUS TAXA
############################################################
force_genus_taxa <- function(ps_obj){
  
  ps_obj <- tax_glom(ps_obj, taxrank = TAX_LEVEL, NArm = FALSE)
  
  gen_vec <- as.character(tax_table(ps_obj)[, TAX_LEVEL])
  gen_vec[is.na(gen_vec) | gen_vec == ""] <- "Unclassified"
  gen_vec <- make.unique(gen_vec)
  
  taxa_names(ps_obj) <- gen_vec
  return(ps_obj)
}

############################################################
# GENERIC INDICATOR RUNNER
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
  
  groups_unique <- unique(ind_df$Group)
  pal <- setNames(base_cols[seq_len(length(groups_unique))],
                  groups_unique)
  
  p <- ggplot(ind_df,
              aes(x = stat,
                  y = Genus,
                  color = Group,
                  size = logP)) +
    geom_point(alpha = 0.9) +
    scale_color_manual(values = pal) +
    scale_size_continuous(range = c(3,8)) +
    labs(title = title_label,
         x = "IndVal",
         y = "Genus") +
    theme_bw() +
    theme(
      axis.title = element_text(face = "bold", size = 16),
      
      # Genus names (Y axis)
      axis.text.y = element_text(
        size = 14,
        face = "bold.italic"
      ),
      
      # X axis text
      axis.text.x = element_text(
        size = 12,
        face = "bold"
      ),
      
      # Title
      plot.title = element_text(
        face = "bold",
        size = 20,
        hjust = 0.5
      ),
      
      # Legend title
      legend.title = element_text(
        size = 16,
        face = "bold"
      ),
      # Legend text
      legend.text = element_text(
        size = 14
      )
    )
  
  grid::grid.newpage()
  print(p)
  
  ggsave(file.path(save_dir,
                   paste0("indicator_", group_col, ".png")),
         p, width = 8, height = 7, dpi = 800)
  
  saveRDS(p,
          file.path(save_dir,
                    paste0("indicator_", group_col, ".rds")))
  
  return(p)
}

############################################################
# 1️⃣ SITE-SPECIFIC INDICATORS
############################################################

site_plots <- list()

for(site in unique(sample_data(ps_all)$Site)){
  
  message("=========== SITE:", site, "===========")
  
  ps_site <- subset_samples(ps_all, Site == site)
  
  site_dir <- file.path(out_base, site)
  dir_create(site_dir)
  
  site_plots[[site]] <- list()
  
  for(grouping in c("Sample_type")){
    
    grouping_dir <- file.path(site_dir, grouping)
    
    p <- run_indicator_generic(ps_site,
                               grouping,
                               grouping_dir,
                               paste(site, "-", grouping))
    
    if(!is.null(p)){
      site_plots[[site]][[grouping]] <- p
    }
  }
  message("=========== SITE:", site, "== DONE========")
}

############################################################
# 2️⃣ GLOBAL SITE1 vs SITE2 INDICATOR
############################################################

message("=========== GLOBAL SITE INDICATOR ===========")

global_site_dir <- file.path(out_base, "Global_Site_Comparison")

p_global <- run_indicator_generic(ps_all,
                                  "Site",
                                  global_site_dir,
                                  "Site1 vs Site2 (Global Indicator)")

############################################################
# 3️⃣ CROSS-SITE VISUAL COMPARISON (by grouping)
############################################################

for(grouping in c("Sample_type")){
  
  p_list <- list()
  
  for(site in names(site_plots)){
    if(!is.null(site_plots[[site]][[grouping]])){
      p_list[[site]] <- site_plots[[site]][[grouping]]
    }
  }
  
  if(length(p_list) == 2){
    
    combined_sites <- p_list[[1]] | p_list[[2]]
    
    print(combined_sites)
    
    ggsave(file.path(out_base,
                     paste0("combined_sites_", grouping, ".png")),
           combined_sites,
           width = 18,
           height = 8,
           dpi = 800)
    
    saveRDS(combined_sites,
            file.path(out_base,
                      paste0("combined_sites_", grouping, ".rds")))
  }
}

message("✅ Indicator analysis completed including GLOBAL site comparison.")