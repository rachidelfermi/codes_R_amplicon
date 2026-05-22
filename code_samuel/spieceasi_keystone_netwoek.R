#!/usr/bin/env Rscript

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
# PARAMETERS
############################################################
base_path <- "/home/bio/Genomics/dada2_github/bulbul/samuel"
ps_file   <- "phyloseq_genus_res_merged_SiteRenamed.rds"

SITE        <- "Grara"
SAMPLE_TYPE <- "Root"   # 🔴 CHANGE HERE manually each run

############################################################
# OUTPUT
############################################################
netpath <- file.path(base_path,
                     "result_and_plot/network_samuel",
                     SITE,
                     SAMPLE_TYPE)
dir_create(netpath)

############################################################
# LOAD
############################################################
setwd(base_path)
ps <- readRDS(ps_file)
unique(sample_data(ps))
############################################################
# DOUBLE SUBSET (EXPLICIT)
############################################################
ps <- subset_samples(ps, Ecosystem == SITE)
ps <- subset_samples(ps, Sample_type == SAMPLE_TYPE)

ps <- prune_samples(sample_sums(ps) > 200, ps)
ps <- prune_taxa(taxa_sums(ps) > 0, ps)

cat("Running:", SITE, "-", SAMPLE_TYPE, "\n")
cat("Samples:", nsamples(ps), "\n")
cat("Taxa:", ntaxa(ps), "\n")

############################################################
# CLEAN TAXONOMY
############################################################
tax_mat <- as.data.frame(tax_table(ps))
for(rank in colnames(tax_mat)){
  tax_mat[[rank]][is.na(tax_mat[[rank]]) | tax_mat[[rank]]==""] <- "Unassigned"
}
tax_table(ps) <- tax_table(as.matrix(tax_mat))

############################################################
# COMPOSITIONAL
############################################################
physeq_obj <- microbiome::transform(ps, "compositional")

############################################################
# TOP TAXA
############################################################
number_of_asv <- 100

asv_table <- as.data.frame(otu_table(physeq_obj))
if(!taxa_are_rows(physeq_obj)) asv_table <- t(asv_table)

top_asvs <- names(sort(rowSums(asv_table), decreasing = TRUE))[1:number_of_asv]
physeq_top <- prune_taxa(top_asvs, physeq_obj)

############################################################
# SPIEC-EASI
############################################################
otu.c <- t(otu_table(physeq_top)@.Data)

net_file <- file.path(netpath, paste0("spiec_", SITE, "_", SAMPLE_TYPE, ".rds"))

if (file.exists(net_file)) {
  net.c <- readRDS(net_file)
} else {
  set.seed(123)
  net.c <- spiec.easi(
    otu.c,
    method = "mb",
    icov.select.params = list(rep.num = 300)
  )
  saveRDS(net.c, net_file)
}

############################################################
# GRAPH
############################################################
n.c <- symBeta(getOptBeta(net.c))
colnames(n.c) <- rownames(n.c) <- colnames(otu.c)

n.pos <- n.c
n.pos[n.pos < 0] <- 0

stool.ig <- graph_from_adjacency_matrix(
  n.pos,
  mode = "undirected",
  weighted = TRUE,
  diag = FALSE
)

E(stool.ig)$weight <- abs(E(stool.ig)$weight)

############################################################
# Zi-Pi → KEYSTONE TAXA
############################################################
modules <- cluster_fast_greedy(stool.ig)
V(stool.ig)$module <- membership(modules)

deg <- igraph::degree(stool.ig)

Zi <- rep(0, length(V(stool.ig)))
for(m in unique(V(stool.ig)$module)){
  idx <- which(V(stool.ig)$module == m)
  k <- deg[idx]
  Zi[idx] <- ifelse(sd(k)==0, 0, (k-mean(k))/sd(k))
}

Pi <- sapply(seq_along(V(stool.ig)), function(i){
  k_i <- igraph::degree(stool.ig, v=i)
  if(k_i==0) return(0)
  neigh <- neighbors(stool.ig, v=i)
  tab <- table(V(stool.ig)$module[neigh])
  1 - sum((tab/k_i)^2)
})

V(stool.ig)$role <- "Peripheral"
V(stool.ig)$role[Zi > 2.5 & Pi <= 0.62] <- "Module hub"
V(stool.ig)$role[Zi <= 2.5 & Pi > 0.62] <- "Connector"
V(stool.ig)$role[Zi > 2.5 & Pi > 0.62] <- "Network hub"

############################################################
# PLOT (LEGEND FIXED)
############################################################
ig_clean <- stool.ig
igraph::vertex_attr(ig_clean) <- list(name = V(stool.ig)$name)

stool.net <- intergraph::asNetwork(ig_clean)
vertex_names <- network::get.vertex.attribute(stool.net, "vertex.names")

tax_df <- as.data.frame(tax_table(physeq_top))
rank_values <- tax_df[match(vertex_names, rownames(tax_df)), "Phylum"]
rank_values[is.na(rank_values)] <- "Unassigned"

top_taxa <- names(sort(table(rank_values), decreasing = TRUE))[1:30]
rank_values[!rank_values %in% top_taxa] <- "Other"

network::set.vertex.attribute(stool.net, "Phylum", rank_values)

roles <- V(stool.ig)$role[match(vertex_names, V(stool.ig)$name)]
network::set.vertex.attribute(stool.net, "role", roles)

phylum_colors <- setNames(
  rep(c("#E31A1C","#1F78B4","#FF7F00","#6A3D9A","#1B9E77","#E7298A","#17BECF"),
      length.out = length(unique(rank_values))),
  unique(rank_values)
)

shape_map <- c(
  "Peripheral"="circle",
  "Connector"="square",
  "Module hub"="triangle",
  "Network hub"="diamond"
)
network::set.vertex.attribute(
  stool.net,
  "size",
  ifelse(V(stool.ig)$role == "Peripheral", 5, 8)
)
p <- ggnet2(
  stool.net,
  node.color = "Phylum",
  node.shape = "role",
  node.size  = "size",
  edge.color = "grey85"
) +
  scale_color_manual(values = phylum_colors, name = "Phylum") +
  scale_shape_manual(values = shape_map, name = "Keystone taxa") +
  guides(size = "none") +   # 🔴 remove size legend
  theme_void()

ggsave(file.path(netpath, "network.png"),
       p, width = 12, height = 10, dpi = 300)

print(p)

cat("DONE:", SITE, "-", SAMPLE_TYPE, "\n")
