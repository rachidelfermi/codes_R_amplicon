############################################################
# V3V4 NETWORK – GRARA
# Loop over Sample_type (Root, Rhizosphere, Bulk soil)
############################################################

suppressPackageStartupMessages({
  library(phyloseq)
  library(microbiome)
  library(tidyverse)
  library(SpiecEasi)
  library(network)
  library(intergraph)
  library(ggnet)
  library(igraph)
  library(fs)
})

############################################################
# CUSTOM 30 DISTINCT COLORS
############################################################

top_30_distinct <- c(
  "#E31A1C","#1F78B4","#33A02C","#FF7F00","#6A3D9A"
  ,"#E7298A","#E6AB02","#17BECF","#D95F02",
  "#66A61E","#A6761D","#666666","#F781BF","#A6CEE3",
  "#A6D854","#FDBF6F","#CAB2D6","#FB9A99","#B2DF8A",
  "#8DA0CB","#E5C494","#FFD92F","#66C2A5","#FC8D62",
  "#7570B3","#377EB8","#A65628","#B3B3B3","#984EA3","#1B9E77"
)

############################################################
# PATH
############################################################

base_path <- "/home/bio/Genomics/dada2_github/bulbul/samuel"
setwd(base_path)

ps_all <- readRDS("ASV_renamed_objects/v3v4_ASVrenamed.rds")

############################################################
# SUBSET GRARA
############################################################

ps_all <- subset_samples(ps_all, Ecosystem == "Grara")
ps_all <- prune_samples(sample_sums(ps_all) > 0, ps_all)

sample_types <- unique(sample_data(ps_all)$Sample_type)

############################################################
# LOOP OVER SAMPLE TYPES
############################################################

for(stype in sample_types){
  
  cat("Processing:", stype, "\n")
  
  # Clean folder name
  stype_clean <- gsub(" ", "_", stype)
  
  ps <- subset_samples(ps_all, Sample_type == stype)
  ps <- prune_taxa(taxa_sums(ps) > 0, ps)
  
  if(ntaxa(ps) < 10){
    cat("Too few taxa, skipping:", stype, "\n")
    next
  }
  
  ##########################################################
  # OUTPUT PATH
  ##########################################################
  
  netpath <- file.path(
    base_path,
    paste0("result_and_plot/network_v3v4_", stype_clean)
  )
  dir_create(netpath)
  
  ##########################################################
  # CLEAN TAXONOMY
  ##########################################################
  
  tax_mat <- as.data.frame(tax_table(ps))
  
  for(rank in c("Phylum","Family","Genus")){
    tax_mat[[rank]][is.na(tax_mat[[rank]]) |
                      tax_mat[[rank]] == "" |
                      tax_mat[[rank]] == "NA"] <- "Unassigned"
  }
  
  tax_table(ps) <- tax_table(as.matrix(tax_mat))
  
  ##########################################################
  # COMPOSITIONAL TRANSFORM
  ##########################################################
  
  physeq_obj <- microbiome::transform(ps, "compositional")
  
  ##########################################################
  # SELECT TOP 100 ASVs
  ##########################################################
  
  number_of_asv <- 100
  
  asv_table <- as.data.frame(otu_table(physeq_obj))
  asv_abundance <- rowSums(asv_table) %>% sort(decreasing = TRUE)
  
  top_asvs <- names(head(asv_abundance, number_of_asv))
  physeq_top <- prune_taxa(top_asvs, physeq_obj)
  
  cat("Number of ASVs:", ntaxa(physeq_top), "\n")
  
  ##########################################################
  # BUILD SPIEC-EASI NETWORK
  ##########################################################
  
  otu.c <- t(otu_table(physeq_top)@.Data)
  
  set.seed(1244)
  
  net.c <- spiec.easi(
    otu.c,
    method = "mb",
    icov.select.params = list(rep.num = 300)
  )
  
  saveRDS(net.c,
          file.path(netpath,
                    paste0("v3v4_", stype_clean, "_network.rds")))
  
  ##########################################################
  # BUILD GRAPH
  ##########################################################
  
  n.c <- symBeta(getOptBeta(net.c))
  colnames(n.c) <- rownames(n.c) <- colnames(otu.c)
  
  stool.ig <- graph_from_adjacency_matrix(
    n.c,
    mode = "undirected",
    weighted = TRUE,
    diag = FALSE
  )
  
  E(stool.ig)$weight <- abs(E(stool.ig)$weight)
  
  ##########################################################
  # SAVE EDGE WEIGHTS
  ##########################################################
  
  edge_df <- as_data_frame(stool.ig, what = "edges")
  write.csv(edge_df,
            file.path(netpath,
                      paste0("v3v4_", stype_clean, "_edge_weights.csv")),
            row.names = FALSE)
  
  ##########################################################
  # SAVE NODE TAXONOMY
  ##########################################################
  
  node_df <- data.frame(
    ASV = V(stool.ig)$name,
    tax_table(physeq_top)[V(stool.ig)$name, ]
  )
  
  write.csv(node_df,
            file.path(netpath,
                      paste0("v3v4_", stype_clean, "_nodes_taxonomy.csv")),
            row.names = FALSE)
  
  ##########################################################
  # FUNCTION TO PLOT BY TAX RANK
  ##########################################################
  
  plot_network_by_rank <- function(rank_name){
    
    stool.net <- asNetwork(stool.ig)
    
    vertex_names <- network::get.vertex.attribute(stool.net, "vertex.names")
    tax_df <- as.data.frame(tax_table(physeq_top))
    
    rank_values <- tax_df[vertex_names, rank_name]
    rank_values[is.na(rank_values)] <- "Unassigned"
    
    network::set.vertex.attribute(
      stool.net,
      attrname = rank_name,
      value = as.character(rank_values)
    )
    
    taxa_levels <- unique(rank_values)
    n_levels <- length(taxa_levels)
    
    if(n_levels > 30){
      cols <- rep(top_30_distinct, length.out = n_levels)
    } else {
      cols <- top_30_distinct[1:n_levels]
    }
    
    names(cols) <- taxa_levels
    
    p <- ggnet2(
      stool.net,
      node.color = rank_name,
      label = TRUE,          # ASV numbers only
      label.size = 3,
      node.size = 8,
      edge.color = "steelblue"
    ) +
      scale_color_manual(values = cols) +
      guides(color = guide_legend(title = rank_name)) +
      theme_void()
    
    ggsave(
      file.path(netpath,
                paste0("v3v4_", stype_clean,
                       "_network_", rank_name, ".jpeg")),
      plot = p,
      width = 12,
      height = 9,
      dpi = 300
    )
    
    print(p)
  }
  
  ##########################################################
  # GENERATE PLOTS
  ##########################################################
  
  plot_network_by_rank("Phylum")
  plot_network_by_rank("Family")
  
  cat("Finished:", stype, "\n\n")
}

cat("✅ All v3v4 compartment networks completed\n")