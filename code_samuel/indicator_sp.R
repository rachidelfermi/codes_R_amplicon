#!/usr/bin/env Rscript
############################################################
## INDICATOR SPECIES — FULL HIERARCHY (ROBUST VERSION)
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
TOP_N     <- 20
P_CUTOFF  <- 0.5   # loosened threshold

path <- "/home/bio/Genomics/dada2_github/bulbul/samuel"
setwd(path)

ps_files <- list(
  V3V4 = "phyloseq_v3v4_asv_10reads_SiteRenamed.rds",
  V5V6 = "phyloseq_v5v6_asv_10reads_SiteRenamed.rds"
)

out_base <- file.path(path, "result_and_plot", "indicator_output_Grara")
dir_create(out_base)

############################################################
# COLORS
############################################################
base_cols <- c(
  "#E7298A",
  "#E6AB02","#1F78B4","#B2DF8A",
  "#FB9A99","#FDBF6F","#33A02C","#E31A1C"

)

############################################################
# INDICATOR FUNCTION
############################################################
run_indicator <- function(ps, site, group_col, region_name, save_dir){
  
  message("--------------------------------------------------")
  message("Running: ", site, " | ", group_col, " | ", region_name)
  
  result <- tryCatch({
    
    ps_sub <- subset_samples(ps, Ecosystem == "Grara" & Site == site)
    ps_sub <- prune_samples(sample_sums(ps_sub) > 0, ps_sub)
    ps_sub <- prune_taxa(taxa_sums(ps_sub) > 0, ps_sub)
    
    message("Samples:", nsamples(ps_sub),
            " | Taxa:", ntaxa(ps_sub))
    
    if(nsamples(ps_sub) < 2){
      message("⚠ Too few samples. Generating empty plot.")
    }
    
    ps_tax <- tax_glom(ps_sub, taxrank = TAX_LEVEL, NArm = FALSE)
    
    tx <- as.data.frame(tax_table(ps_tax))
    tax_vec <- as.character(tx[[TAX_LEVEL]])
    tax_vec[is.na(tax_vec) | tax_vec == ""] <- paste0("Unclassified_", TAX_LEVEL)
    taxa_names(ps_tax) <- make.unique(tax_vec)
    
    meta <- as(sample_data(ps_tax), "data.frame")
    groups <- factor(meta[[group_col]])
    
    if(length(unique(groups)) < 2){
      message("⚠ Only one group detected. Cannot run multipatt.")
      p_empty <- ggplot() +
        annotate("text", x=0, y=0,
                 label="Only one group present",
                 size=6) +
        theme_void() +
        labs(title=paste(site,"-",region_name),
             subtitle=paste("Grouping by",group_col))
      print(p_empty)
      ggsave(file.path(save_dir,
                       paste0("indicator_", region_name, ".png")),
             p_empty, width=8, height=6, dpi=300)
      saveRDS(p_empty,
              file.path(save_dir,
                        paste0("indicator_", region_name, ".rds")))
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
    ind_df$Taxon <- rownames(ind_df)
    
    # Save FULL results
    write.csv(ind_df,
              file.path(save_dir,
                        paste0("indicator_FULL_", region_name, ".csv")),
              row.names = FALSE)
    
    ind_df <- ind_df %>%
      mutate(
        padj = p.adjust(p.value, method = "BH"),
        sig_type = case_when(
          padj <= P_CUTOFF ~ "BH_0.1",
          p.value <= 0.05 ~ "Raw_0.05",
          TRUE ~ "NS"
        )
      ) %>%
      filter(sig_type != "NS")
    
    if(nrow(ind_df) == 0){
      message("⚠ No significant indicators found.")
      
      p_empty <- ggplot() +
        annotate("text", x=0, y=0,
                 label="No significant indicators",
                 size=6) +
        theme_void() +
        labs(title=paste(site,"-",region_name),
             subtitle=paste("Grouping by",group_col))
      
      print(p_empty)
      
      ggsave(file.path(save_dir,
                       paste0("indicator_", region_name, ".png")),
             p_empty, width=8, height=6, dpi=300)
      
      saveRDS(p_empty,
              file.path(save_dir,
                        paste0("indicator_", region_name, ".rds")))
      
      return(NULL)
    }
    
    ind_df <- ind_df %>%
      mutate(
        Group = levels(groups)[index],
        logP  = -log10(padj)
      )
    
    if(!is.null(TOP_N)){
      ind_df <- ind_df %>%
        arrange(Group, desc(stat)) %>%
        group_by(Group) %>%
        slice_head(n = TOP_N) %>%
        ungroup()
    }
    
    write.csv(ind_df,
              file.path(save_dir,
                        paste0("indicator_", region_name, ".csv")),
              row.names = FALSE)
    
    ind_df$Taxon <- factor(ind_df$Taxon,
                           levels = rev(unique(ind_df$Taxon)))
    
    groups_unique <- unique(ind_df$Group)
    pal <- setNames(base_cols[seq_len(length(groups_unique))],
                    groups_unique)
    
    p <- ggplot(ind_df,
                aes(x = stat,
                    y = Taxon,
                    color = Group,
                    size = logP)) +
      geom_point(alpha = 0.9) +
      scale_color_manual(values = pal) +
      scale_size_continuous(range = c(3,8)) +
      labs(
        title = paste(site, "-", region_name),
        subtitle = paste("Grouping by", group_col),
        x = "IndVal",
        y = TAX_LEVEL
      ) +
      theme_bw() +
      theme(
        axis.title = element_text(face="bold"),
        axis.text.y = element_text(face="bold"),
        plot.title = element_text(face="bold", hjust=0.5)
      )
    
    print(p)
    
    ggsave(file.path(save_dir,
                     paste0("indicator_", region_name, ".png")),
           p, width = 9, height = 7, dpi = 300)
    
    saveRDS(p,
            file.path(save_dir,
                      paste0("indicator_", region_name, ".rds")))
    
    return(p)
    
  }, error = function(e){
    message("❌ ERROR: ", e$message)
    return(NULL)
  })
  
  return(result)
}

############################################################
# MAIN PIPELINE
############################################################

site_plots <- list()

for(site in c("Site1","Site2")){
  
  message("=========== SITE:", site, "===========")
  
  site_dir <- file.path(out_base, site)
  dir_create(site_dir)
  
  site_plots[[site]] <- list()
  
  for(grouping in c("Sample_type","Plant_type")){
    
    message("---- Grouping:", grouping)
    
    grouping_dir <- file.path(site_dir, grouping)
    dir_create(grouping_dir)
    
    region_plots <- list()
    
    for(region in names(ps_files)){
      ps <- readRDS(ps_files[[region]])
      p <- run_indicator(ps, site, grouping, region, grouping_dir)
      if(!is.null(p)) region_plots[[region]] <- p
    }
    
    if(length(region_plots) > 0){
      combined_region <- wrap_plots(region_plots)
      
      print(combined_region)
      
      ggsave(file.path(grouping_dir, "combined_regions.png"),
             combined_region,
             width = 14,
             height = 7,
             dpi = 300)
      
      saveRDS(combined_region,
              file.path(grouping_dir, "combined_regions.rds"))
      
      site_plots[[site]][[grouping]] <- combined_region
    }
  }
}

############################################################
# CROSS-SITE COMPARISON
############################################################

for(grouping in c("Sample_type","Plant_type")){
  
  p_list <- list()
  
  for(site in c("Site1","Site2")){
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
           width = 16,
           height = 8,
           dpi = 300)
    
    saveRDS(combined_sites,
            file.path(out_base,
                      paste0("combined_sites_", grouping, ".rds")))
  }
}

message("✅ Full hierarchical indicator pipeline completed with logging.")