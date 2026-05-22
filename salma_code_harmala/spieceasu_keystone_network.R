############################################################
# HARMALA NETWORK – SPIEC-EASI + ZiPi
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
# COLORS (FIXED)
############################################################
top_30_distinct <- c(
  "#E31A1C","#1F78B4","#FF7F00","#6A3D9A",
  "#1B9E77","#E7298A","#17BECF",
  "#666666","#F781BF","#A6CEE3",
  "#A6D854","#FDBF6F","#CAB2D6","#FB9A99",
  "#FFD92F",
  "#7570B3"
)

############################################################
# PATH
############################################################
base_path <- "/home/bio/Genomics/dada2_github/salma_harmala/dada2"
setwd(base_path)

ps <- readRDS("phyloseq_harmala.rds")

############################################################
# CLEAN METADATA + REMOVE SEEDS
############################################################
meta <- data.frame(sample_data(ps))

# Clean metadata
meta$Year <- trimws(meta$Year)
meta$Compartment <- trimws(meta$Compartment)

# Keep only non-seed samples
meta <- meta[meta$Compartment != "Seeds", ]
unique(meta$Compartment)
# Update phyloseq object
ps <- prune_samples(rownames(meta), ps)

# Reassign cleaned metadata
sample_data(ps) <- meta

# Remove taxa with zero abundance after filtering
ps <- prune_taxa(taxa_sums(ps) > 0, ps)

############################################################
# SUBSET
############################################################
YEAR <- "First year"
COMP <- "Roots"

ps <- subset_samples(ps, Year == YEAR)
ps <- subset_samples(ps, Compartment == COMP)

ps <- prune_samples(sample_sums(ps) > 50, ps)
ps <- prune_taxa(taxa_sums(ps) > 10, ps)

############################################################
# OUTPUT
############################################################
netpath <- file.path(base_path, "..","result_and_plot/network_harmala",
                     paste0(gsub(" ", "_", YEAR), "_", COMP))
dir_create(netpath)

############################################################
# CLEAN TAXONOMY
############################################################
tax_mat <- as.data.frame(tax_table(ps))

for(rank in c("Phylum","Family","Genus")){
  tax_mat[[rank]][is.na(tax_mat[[rank]]) | tax_mat[[rank]] == ""] <- "Unassigned"
}

tax_table(ps) <- tax_table(as.matrix(tax_mat))

############################################################
# COMPOSITIONAL
############################################################
physeq_obj <- microbiome::transform(ps, "compositional")

############################################################
# TOP ASVs
############################################################
number_of_asv <- 100
asv_table <- as.data.frame(otu_table(physeq_obj))
if(!taxa_are_rows(physeq_obj)) asv_table <- t(asv_table)

top_asvs <- names(sort(rowSums(asv_table), decreasing = TRUE))[1:number_of_asv]
physeq_top <- prune_taxa(top_asvs, physeq_obj)

############################################################
# SPIEC-EASI
############################################################
############################################################
# LOAD EXISTING SPIEC-EASI NETWORK IF AVAILABLE
# OTHERWISE RUN AND SAVE
############################################################

network_file <- file.path(outdir, "spiec_easi_network.rds")

# OTU matrix
otu.c <- t(otu_table(physeq_top)@.Data)

if (file.exists(network_file)) {
  
  message("Loading existing SPIEC-EASI network...")
  
  net.c <- readRDS(network_file)
  
} else {
  
  message("Running SPIEC-EASI network inference...")
  
  net.c <- spiec.easi(
    otu.c,
    method = "mb",
    icov.select.params = list(rep.num = 300)
  )
  
  saveRDS(net.c, network_file)
  
  message("Network saved to: ", network_file)
}

############################################################
# GRAPH
############################################################
n.c <- symBeta(getOptBeta(net.c))
colnames(n.c) <- rownames(n.c) <- colnames(otu.c)
# keep original signed matrix
n.raw <- n.c

# POSITIVE network for topology (modules + ZiPi)
n.pos <- n.raw
n.pos[n.pos < 0] <- 0

stool.ig <- graph_from_adjacency_matrix(
  n.pos,
  mode = "undirected",
  weighted = TRUE,
  diag = FALSE
)
E(stool.ig)$weight <- abs(E(stool.ig)$weight)

############################################################
# Zi-Pi
############################################################
modules <- igraph::cluster_fast_greedy(stool.ig)
V(stool.ig)$module <- membership(modules)

deg <- igraph::degree(stool.ig)

Zi <- rep(0, length(V(stool.ig)))
for(m in unique(V(stool.ig)$module)){
  idx <- which(V(stool.ig)$module == m)
  k <- deg[idx]
  Zi[idx] <- ifelse(sd(k)==0, 0, (k-mean(k))/sd(k))
}
V(stool.ig)$Zi <- Zi

Pi <- sapply(seq_along(V(stool.ig)), function(i){
  k_i <- igraph::degree(stool.ig, v=i)
  if(k_i==0) return(0)
  neigh <- igraph::neighbors(stool.ig, v=i)
  tab <- table(V(stool.ig)$module[neigh])
  1 - sum((tab/k_i)^2)
})
V(stool.ig)$Pi <- Pi

V(stool.ig)$role <- "Peripheral"
V(stool.ig)$role[Zi > 2.5 & Pi <= 0.62] <- "Module hub"
V(stool.ig)$role[Zi <= 2.5 & Pi > 0.62] <- "Connector"
V(stool.ig)$role[Zi > 2.5 & Pi > 0.62] <- "Network hub"

############################################################
# EXPORT ZiPi
############################################################
zipi_df <- data.frame(
  ASV = V(stool.ig)$name,
  module = V(stool.ig)$module,
  degree = deg,
  Zi = Zi,
  Pi = Pi,
  role = V(stool.ig)$role
)

write.csv(zipi_df, file.path(netpath,"ZiPi_table.csv"), row.names=FALSE)
############################################################
# EXPORT EDGES
############################################################
edge_df <- as_data_frame(stool.ig, what = "edges")
write.csv(edge_df, file.path(netpath, "edges.csv"), row.names = FALSE)

############################################################
# EXPORT ADJACENCY MATRIX
############################################################
adj_mat <- as.matrix(as_adjacency_matrix(stool.ig, attr = "weight"))
write.csv(adj_mat, file.path(netpath, "adjacency_matrix.csv"))

############################################################
# EXPORT NODE ATTRIBUTES (WITH TAXONOMY)
############################################################
tax_df <- as.data.frame(tax_table(physeq_top))

node_df <- data.frame(
  ASV = V(stool.ig)$name,
  module = V(stool.ig)$module,
  degree = deg,
  Zi = Zi,
  Pi = Pi,
  role = V(stool.ig)$role
)

node_df <- cbind(node_df, tax_df[match(node_df$ASV, rownames(tax_df)), ])

write.csv(node_df, file.path(netpath, "nodes_full.csv"), row.names = FALSE)

############################################################
# GLOBAL NETWORK STATS
############################################################
net_stats <- data.frame(
  nodes = vcount(stool.ig),
  edges = ecount(stool.ig),
  density = edge_density(stool.ig),
  modularity = modularity(modules),
  avg_degree = mean(deg),
  clustering_coeff = transitivity(stool.ig, type = "average")
)

write.csv(net_stats, file.path(netpath, "network_stats.csv"), row.names = FALSE)
############################################################
# PLOT FUNCTION
############################################################
plot_network_by_rank <- function(rank_name){
  
  ig_clean <- stool.ig
  igraph::vertex_attr(ig_clean) <- list(name = V(stool.ig)$name)
  
  stool.net <- intergraph::asNetwork(ig_clean)
  vertex_names <- network::get.vertex.attribute(stool.net, "vertex.names")
  
  ############################################################
  # TAXONOMY
  ############################################################
  tax_df <- as.data.frame(tax_table(physeq_top))
  rank_values <- tax_df[match(vertex_names, rownames(tax_df)), rank_name]
  rank_values[is.na(rank_values)] <- "Unassigned"
  
  # ---- collapse to top 30 phyla
  top_taxa <- names(sort(table(rank_values), decreasing = TRUE))[1:30]
  rank_values[!rank_values %in% top_taxa] <- "Other"
  
  network::set.vertex.attribute(stool.net, rank_name, rank_values)
  
  ############################################################
  # Zi-Pi roles
  ############################################################
  roles <- V(stool.ig)$role[match(vertex_names, V(stool.ig)$name)]
  network::set.vertex.attribute(stool.net, "role", roles)
  
  ############################################################
  # LABELS → only important nodes
  ############################################################
  labels <- ifelse(
    roles %in% c("Connector","Module hub","Network hub"),
    vertex_names,
    ""
  )
  
  ############################################################
  # COLORS (Phylum)
  ############################################################
  phylum_levels <- unique(rank_values)
  
  phylum_colors <- setNames(
    rep(top_30_distinct, length.out = length(phylum_levels)),
    phylum_levels
  )
  
  ############################################################
  # SHAPES (Zi-Pi)
  ############################################################
  shape_map <- c(
    "Peripheral"  = "circle",
    "Connector"   = "square",
    "Module hub"  = "triangle",
    "Network hub" = "diamond"
  )
  
  ############################################################
  # PLOT
  ############################################################
  p <- ggnet2(
    stool.net,
    node.color = rank_name,   # ✅ Phylum color
    node.shape = "role",      # ✅ ZiPi shape
    node.size  = 6,
    edge.color = "grey85",
    label      = labels,
    label.size = 3,
    color      = NA
  ) +
    scale_color_manual(values = phylum_colors, name = rank_name) +
    scale_shape_manual(values = shape_map, name = "Zi-Pi role") +
    theme_void()
  
  ############################################################
  # SAVE
  ############################################################
  ggsave(file.path(netpath, paste0("network_", rank_name, "_zipi.png")),
         p, width = 12, height = 10, dpi = 300)
  ggsave(file.path(netpath, paste0("network_", rank_name, "_zipi.jpeg")),
         p, width = 12, height = 10, dpi = 300)
  print(p)
}
############################################################
# RUN
############################################################
plot_network_by_rank("Phylum")

cat("✅ DONE: Network + ZiPi exported\n")

