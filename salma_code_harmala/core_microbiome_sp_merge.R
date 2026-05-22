#!/usr/bin/env Rscript
############################################################
## CORE MICROBIOME — MERGED GENUS (NO REGION)
## Structure:
##   1) Global Site core
##   2) Per Site:
##        - Sample_type core
##        - Plant_type core
############################################################

suppressPackageStartupMessages({
  library(fs)
  library(phyloseq)
  library(microbiome)
  library(tidyverse)
  library(ggplot2)
  library(patchwork)
})

############################################################
# PARAMETERS
############################################################
TAX_LEVEL  <- "Genus"
DETECTION  <- 0.01
PREVALENCE <- 0.5
TOP_N      <- 30

path <- "/home/bio/Genomics/dada2_github/bulbul/samuel"
setwd(path)

ps_file <- "phyloseq_genus_res_merged_SiteRenamed.rds"

core_base_dir <- file.path(path,
                           "result_and_plot",
                           "core_output_merged_genus")
dir_create(core_base_dir)

############################################################
# COLOR PALETTE (30)
############################################################
base_cols <- c(
  "#1B9E77","#D95F02","#7570B3","#E7298A","#66A61E",
  "#E6AB02","#A6761D","#666666","#1F78B4","#B2DF8A",
  "#FB9A99","#CAB2D6","#FDBF6F","#33A02C","#E31A1C",
  "#6A3D9A","#FF7F00","#A6CEE3","#B15928","#17BECF",
  "#8DD3C7","#FFFFB3","#BEBADA","#FB8072","#80B1D3",
  "#FDB462","#B3DE69","#FCCDE5","#BC80BD","#CCEBC5"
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
# CORE GENERIC FUNCTION
############################################################
run_core_generic <- function(ps_obj, group_col, save_dir, title_label){
  
  dir_create(save_dir)
  
  ps_tax <- force_genus_taxa(ps_obj)
  ps_comp <- microbiome::transform(ps_tax, "compositional")
  
  md <- as(sample_data(ps_comp), "data.frame")
  groups <- factor(md[[group_col]])
  
  group_means <- list()
  
  for (lev in levels(groups)){
    
    keep_ids <- rownames(md)[groups == lev]
    if (length(keep_ids) == 0) next
    
    ps_g <- prune_samples(keep_ids, ps_comp)
    
    core_taxa <- microbiome::core_members(
      ps_g,
      detection  = DETECTION,
      prevalence = PREVALENCE
    )
    
    if (length(core_taxa) == 0) next
    
    mat <- as(otu_table(ps_g), "matrix")
    if (!taxa_are_rows(ps_g)) mat <- t(mat)
    
    mat <- mat[rownames(mat) %in% core_taxa, , drop = FALSE]
    rel <- sweep(mat, 2, colSums(mat), "/")
    mean_rel <- rowMeans(rel, na.rm = TRUE)
    mean_rel <- mean_rel / sum(mean_rel)
    
    group_means[[lev]] <- mean_rel
  }
  
  if (length(group_means) == 0){
    message("⚠ No core taxa detected for ", group_col)
    return(NULL)
  }
  
  core_long <- bind_rows(lapply(names(group_means), function(l){
    tibble(
      Group = l,
      Taxon = names(group_means[[l]]),
      MeanRelativeAbundance = as.numeric(group_means[[l]])
    )
  }))
  
  # Top N globally
  tax_order <- core_long %>%
    group_by(Taxon) %>%
    summarise(total = sum(MeanRelativeAbundance),
              .groups = "drop") %>%
    arrange(desc(total)) %>%
    slice_head(n = TOP_N) %>%
    pull(Taxon)
  
  core_long <- core_long %>%
    mutate(Taxon = ifelse(Taxon %in% tax_order,
                          Taxon,
                          "Others")) %>%
    group_by(Group, Taxon) %>%
    summarise(MeanRelativeAbundance = sum(MeanRelativeAbundance),
              .groups = "drop")
  
  core_long$Taxon <- factor(core_long$Taxon,
                            levels = c(tax_order, "Others"))
  
  pal <- setNames(base_cols[seq_len(length(tax_order))],
                  tax_order)
  pal["Others"] <- "#D9D9D9"
  
  write.csv(core_long,
            file.path(save_dir, "core_long.csv"),
            row.names = FALSE)
  
  p <- ggplot(core_long,
              aes(x = Group,
                  y = MeanRelativeAbundance,
                  fill = Taxon)) +
    geom_bar(stat = "identity",
             position = "stack",
             color = "white") +
    scale_fill_manual(values = pal) +
    scale_y_continuous(limits = c(0,1)) +
    labs(title = title_label,
         x = group_col,
         y = "Relative abundance (within core)") +
    theme_bw() +
    theme(
      panel.grid = element_blank(),
      plot.title = element_text(face="bold", hjust=0.5),
      axis.text.x = element_text(angle=45, hjust=1, face="bold")
    )
  
  print(p)
  
  ggsave(file.path(save_dir, "core_plot.png"),
         p, width = 8, height = 5, dpi = 300)
  
  saveRDS(p,
          file.path(save_dir, "core_plot.rds"))
  
  return(p)
}

############################################################
# 1️⃣ GLOBAL SITE CORE
############################################################
message("=========== GLOBAL SITE CORE ===========")

global_site_dir <- file.path(core_base_dir, "Global_Site")
run_core_generic(ps_all,
                 "Site",
                 global_site_dir,
                 "Global Core — Site1 vs Site2")

############################################################
# 2️⃣ PER SITE CORE
############################################################
for(site in unique(sample_data(ps_all)$Site)){
  
  message("=========== SITE:", site, "===========")
  
  ps_site <- subset_samples(ps_all, Site == site)
  
  site_dir <- file.path(core_base_dir, site)
  dir_create(site_dir)
  
  for(grouping in c("Sample_type","Plant_type")){
    
    message("---- Core for ", grouping)
    
    grouping_dir <- file.path(site_dir, grouping)
    
    run_core_generic(ps_site,
                     grouping,
                     grouping_dir,
                     paste(site, "-", grouping, "Core"))
  }
}

message("✅ Core microbiome analysis completed (merged genus).")