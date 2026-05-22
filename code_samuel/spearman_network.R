############################################################
# SPEARMAN ASV NETWORKS
# v3v4 + v5v6
############################################################

suppressPackageStartupMessages({
  library(phyloseq)
  library(microbiome)
  library(tidyverse)
  library(igraph)
  library(network)
  library(intergraph)
  library(ggnet)
  library(Hmisc)
  library(fs)
})

############################################################
# 30 DISTINCT COLORS
############################################################

top_30_distinct <- c(
  "#E31A1C","#1F78B4","#33A02C","#FF7F00","#6A3D9A",
  "#1B9E77","#E7298A","#E6AB02","#17BECF","#D95F02",
  "#66A61E","#A6761D","#666666","#F781BF","#A6CEE3",
  "#A6D854","#FDBF6F","#CAB2D6","#FB9A99","#B2DF8A",
  "#8DA0CB","#E5C494","#FFD92F","#66C2A5","#FC8D62",
  "#7570B3","#377EB8","#A65628","#B3B3B3","#984EA3"
)

############################################################
# PATH
############################################################

base_path <- "/home/bio/Genomics/dada2_github/bulbul/samuel"
setwd(base_path)

out_root <- file.path(base_path, "result_and_plot/spearman_network")
dir_create(out_root)

############################################################
# FUNCTION TO BUILD SPEARMAN NETWORK
############################################################

build_spearman_network <- function(ps_file, region_name){
  
  cat("====================================\n")
  cat("Processing region:", region_name, "\n")
  
  ps_all <- readRDS(ps_file)
  
  # Subset Grara
  ps_all <- subset_samples(ps_all, Ecosystem == "Grara")
  ps_all <- prune_samples(sample_sums(ps_all) > 0, ps_all)
  
  sample_types <- unique(sample_data(ps_all)$Sample_type)
  
  for(stype in sample_types){
    
    cat("\nCompartment:", stype, "\n")
    
    stype_clean <- gsub(" ", "_", stype)
    
    # SAFE subsetting (no NSE issue)
    ps <- subset_samples(ps_all, Sample_type %in% c(stype))
    ps <- prune_taxa(taxa_sums(ps) > 0, ps)
    
    cat("Samples:", nsamples(ps), "\n")
    cat("Total taxa:", ntaxa(ps), "\n")
    
    if(nsamples(ps) < 4){
      cat("Too few samples, skipping\n")
      next
    }
    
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
    # SELECT TOP ASVs
    ##########################################################
    
    number_of_asv <- 50
    
    asv_table <- as.data.frame(otu_table(physeq_obj))
    asv_abundance <- rowSums(asv_table) %>% sort(decreasing = TRUE)
    
    number_of_asv <- min(number_of_asv, length(asv_abundance))
    top_asvs <- names(head(asv_abundance, number_of_asv))
    
    physeq_top <- prune_taxa(top_asvs, physeq_obj)
    
    cat("Using top", ntaxa(physeq_top), "ASVs\n")
    
    otu.c <- t(otu_table(physeq_top)@.Data)
    
    ##########################################################
    # SPEARMAN CORRELATION
    ##########################################################
    
    cor_res <- rcorr(otu.c, type = "spearman")
    
    cor_mat <- cor_res$r
    p_mat  <- cor_res$P
    
    diag(cor_mat) <- 0
    diag(p_mat)   <- 1
    
    # FDR correction
    p_adj <- matrix(p.adjust(p_mat, method = "fdr"),
                    nrow = nrow(p_mat))
    
    # Threshold filtering
    threshold <- 0.6
    
    adj_mat <- cor_mat
    adj_mat[p_adj > 0.05 | abs(cor_mat) < threshold] <- 0
    
    ##########################################################
    # BUILD GRAPH
    ##########################################################
    
    stool.ig <- graph_from_adjacency_matrix(
      adj_mat,
      mode = "undirected",
      weighted = TRUE,
      diag = FALSE
    )
    
    cat("Nodes:", vcount(stool.ig), "\n")
    cat("Edges:", ecount(stool.ig), "\n")
    
    if(ecount(stool.ig) == 0){
      cat("No edges detected.\n")
      next
    }
    
    ##########################################################
    # OUTPUT FOLDER
    ##########################################################
    
    netpath <- file.path(out_root,
                         paste0(region_name, "_", stype_clean))
    dir_create(netpath)
    
    ##########################################################
    # SAVE EDGE WEIGHTS
    ##########################################################
    
    edge_df <- as_data_frame(stool.ig, what = "edges")
    write.csv(edge_df,
              file.path(netpath, "edge_weights.csv"),
              row.names = FALSE)
    
    ##########################################################
    # SAVE NODE TAXONOMY
    ##########################################################
    
    node_df <- data.frame(
      ASV = V(stool.ig)$name,
      tax_table(physeq_top)[V(stool.ig)$name, ]
    )
    
    write.csv(node_df,
              file.path(netpath, "nodes_taxonomy.csv"),
              row.names = FALSE)
    
    ##########################################################
    # SAVE NETWORK STATISTICS
    ##########################################################
    
    stats_df <- data.frame(
      nodes      = vcount(stool.ig),
      edges      = ecount(stool.ig),
      density    = edge_density(stool.ig),
      avg_degree = mean(degree(stool.ig)),
      clustering = transitivity(stool.ig, type="global"),
      modularity = modularity(cluster_fast_greedy(stool.ig))
    )
    
    write.csv(stats_df,
              file.path(netpath, "network_statistics.csv"),
              row.names = FALSE)
    
    ##########################################################
    # PLOT FUNCTION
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
        label = TRUE,
        label.size = 3,
        node.size = 8,
        edge.color = "steelblue"
      ) +
        scale_color_manual(values = cols) +
        guides(color = guide_legend(title = rank_name)) +
        theme_void()
      
      ggsave(file.path(netpath,
                       paste0("network_", rank_name, ".jpeg")),
             plot = p,
             width = 12,
             height = 9,
             dpi = 300)
      
      print(p)
    }
    
    plot_network_by_rank("Phylum")
    plot_network_by_rank("Family")
    
  }
}

############################################################
# RUN FOR BOTH REGIONS
############################################################

build_spearman_network(
  "ASV_renamed_objects/v3v4_ASVrenamed.rds",
  "v3v4"
)

build_spearman_network(
  "ASV_renamed_objects/v5v6_ASVrenamed.rds",
  "v5v6"
)

cat("\n✅ Spearman networks completed for v3v4 and v5v6\n")