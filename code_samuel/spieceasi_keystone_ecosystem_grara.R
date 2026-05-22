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

SITE <- "Grara"

############################################################
# OUTPUT
############################################################
netpath <- file.path(
  base_path,
  "result_and_plot/network_samuel_keystone_ecosystem",
  SITE
)

dir_create(netpath)

############################################################
# LOAD
############################################################
setwd(base_path)

ps <- readRDS(ps_file)

############################################################
# SUBSET WHOLE ECOSYSTEM
############################################################
ps <- subset_samples(ps, Ecosystem == SITE)

ps <- prune_samples(sample_sums(ps) > 200, ps)
ps <- prune_taxa(taxa_sums(ps) > 0, ps)

cat("Running WHOLE ecosystem:", SITE, "\n")
cat("Samples:", nsamples(ps), "\n")

############################################################
# CLEAN TAXONOMY
############################################################
tax_mat <- as.data.frame(tax_table(ps))

for(rank in colnames(tax_mat)){
  
  tax_mat[[rank]][
    is.na(tax_mat[[rank]]) |
      tax_mat[[rank]] == ""
  ] <- "Unassigned"
}

tax_table(ps) <- tax_table(as.matrix(tax_mat))

############################################################
# PREVALENCE FILTER
############################################################
prev_threshold <- 0.5
max_taxa <- 40

keep_list <- list()

for(st in unique(sample_data(ps)$Sample_type)){
  
  ps_sub <- subset_samples(ps, Sample_type == st)
  
  otu_mat <- as.data.frame(otu_table(ps_sub))
  
  if(!taxa_are_rows(ps_sub)){
    otu_mat <- t(otu_mat)
  }
  
  prevalence <- rowSums(otu_mat > 0) / ncol(otu_mat)
  
  keep_taxa_st <- names(
    sort(prevalence, decreasing = TRUE)
  )
  
  keep_taxa_st <- head(keep_taxa_st, max_taxa)
  
  keep_list[[st]] <- keep_taxa_st
  
  cat(
    "Sample_type:", st,
    "| Taxa kept:", length(keep_taxa_st),
    "\n"
  )
}

keep_taxa <- unique(unlist(keep_list))

ps_filt <- prune_taxa(keep_taxa, ps)

cat(
  "TOTAL unique taxa after merge:",
  ntaxa(ps_filt),
  "\n"
)

############################################################
# COMPOSITIONAL TRANSFORMATION
############################################################
physeq_obj <- microbiome::transform(
  ps_filt,
  "compositional"
)

############################################################
# SPIEC-EASI
############################################################
otu.c <- t(otu_table(physeq_obj)@.Data)

net_file <- file.path(
  netpath,
  paste0("spiec_", SITE, "_whole_ecosystem.rds")
)

if(file.exists(net_file)){
  
  net.c <- readRDS(net_file)
  
} else {
  
  set.seed(123)
  
  net.c <- spiec.easi(
    otu.c,
    method = "mb",
    icov.select.params = list(rep.num = 500)
  )
  
  saveRDS(net.c, net_file)
}

############################################################
# GRAPH
############################################################
n.c <- symBeta(getOptBeta(net.c))

colnames(n.c) <- rownames(n.c) <- colnames(otu.c)

############################################################
# POSITIVE EDGES ONLY
############################################################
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
# MODULE DETECTION
############################################################
modules <- cluster_fast_greedy(stool.ig)

V(stool.ig)$module <- membership(modules)

############################################################
# Zi
############################################################
deg <- igraph::degree(stool.ig)

Zi <- rep(0, length(V(stool.ig)))

for(m in unique(V(stool.ig)$module)){
  
  idx <- which(V(stool.ig)$module == m)
  
  k <- deg[idx]
  
  Zi[idx] <- ifelse(
    sd(k) == 0,
    0,
    (k - mean(k)) / sd(k)
  )
}

############################################################
# Pi
############################################################
Pi <- sapply(seq_along(V(stool.ig)), function(i){
  
  k_i <- igraph::degree(stool.ig, v = i)
  
  if(k_i == 0){
    return(0)
  }
  
  neigh <- neighbors(stool.ig, v = i)
  
  tab <- table(V(stool.ig)$module[neigh])
  
  1 - sum((tab / k_i)^2)
})

############################################################
# ECOLOGICAL ROLES
############################################################
V(stool.ig)$role <- "Peripheral"

V(stool.ig)$role[
  Zi > 2.5 & Pi <= 0.62
] <- "Module hub"

V(stool.ig)$role[
  Zi <= 2.5 & Pi > 0.62
] <- "Keystone"

V(stool.ig)$role[
  Zi > 2.5 & Pi > 0.62
] <- "Network hub"

############################################################
# CLEAN NETWORK OBJECT
############################################################
ig_clean <- stool.ig

igraph::vertex_attr(ig_clean) <- list(
  name = V(stool.ig)$name
)

stool.net <- intergraph::asNetwork(ig_clean)

vertex_names <- network::get.vertex.attribute(
  stool.net,
  "vertex.names"
)

############################################################
# ASSIGN SAMPLE TYPE TO EACH TAXON
############################################################
sample_type <- sample_data(ps_filt)$Sample_type

otu_mat <- as.data.frame(otu_table(ps_filt))

if(!taxa_are_rows(ps_filt)){
  otu_mat <- t(otu_mat)
}

asv_sample_type <- apply(otu_mat, 1, function(x){
  sample_type[which.max(x)]
})

asv_sample_type <- asv_sample_type[
  match(vertex_names, names(asv_sample_type))
]

############################################################
# NETWORK ATTRIBUTES
############################################################
network::set.vertex.attribute(
  stool.net,
  "Sample_type",
  asv_sample_type
)

network::set.vertex.attribute(
  stool.net,
  "role",
  V(stool.ig)$role
)

############################################################
# COLORS
############################################################
sample_colors <- c(
  "Root"        = "#0072B2",
  "Rhizosphere" = "#D95F02",
  "Shoot"       = "#009E73",
  "Bulk soil"   = "#CC79A7"
)

############################################################
# SHAPES
############################################################
shape_map <- c(
  "Peripheral" = "circle",
  "Keystone"   = "square",
  "Module hub" = "triangle",
  "Network hub" = "diamond"
)

############################################################
# NODE SIZE
############################################################
network::set.vertex.attribute(
  stool.net,
  "size",
  ifelse(
    V(stool.ig)$role == "Peripheral",
    5,
    9
  )
)

############################################################
# PLOT
############################################################
p <- ggnet2(
  stool.net,
  node.color = "Sample_type",
  node.shape = "role",
  edge.color = "black",
  edge.size  = 0.3
) +
  
  scale_color_manual(
    values = sample_colors,
    name = "Sample type"
  ) +
  
  scale_shape_manual(
    values = shape_map,
    name = NULL
  ) +
  
  guides(
    color = guide_legend(order = 1),
    shape = guide_legend(order = 2),
    size = "none"
  ) +
  
  ggtitle("") +
  
  theme_void() +
  
  theme(
    plot.title = element_text(
      face = "bold",
      size = 22,
      hjust = 0.5
    ),
    
    legend.title = element_text(
      face = "bold",
      size = 16
    ),
    
    legend.text = element_text(
      size = 14
    )
  )

############################################################
# DISPLAY
############################################################
grid::grid.newpage()
print(p)

############################################################
# SAVE FIGURE
############################################################
ggsave(
  file.path(netpath, "network_whole_ecosystem.png"),
  p,
  width = 12,
  height = 10,
  dpi = 1200
)

############################################################
# EXPORT Zi-Pi TABLE
############################################################
############################################################
# EXPORT Zi-Pi TABLE WITH TAXONOMY + SEQUENCES
############################################################

############################################################
# TAXONOMY TABLE
############################################################
tax_df <- as.data.frame(tax_table(ps_filt))

tax_df$ASV <- rownames(tax_df)

############################################################
# DNA SEQUENCES
############################################################
seq_vec <- as.character(refseq(ps_filt))

seq_df <- data.frame(
  ASV = taxa_names(ps_filt),
  Sequence = seq_vec,
  stringsAsFactors = FALSE
)

############################################################
# MERGE ZiPi + TAXONOMY + SEQUENCE
############################################################
zipi_df <- data.frame(
  ASV = vertex_names,
  Zi = Zi,
  Pi = Pi,
  role = V(stool.ig)$role,
  Sample_type = asv_sample_type,
  stringsAsFactors = FALSE
)

############################################################
# ADD TAXONOMY
############################################################
zipi_df <- left_join(
  zipi_df,
  tax_df,
  by = "ASV"
)

############################################################
# ADD SEQUENCES
############################################################
zipi_df <- left_join(
  zipi_df,
  seq_df,
  by = "ASV"
)

############################################################
# SAVE
############################################################
write.csv(
  zipi_df,
  file.path(
    netpath,
    "ZiPi_nodes_with_taxonomy_sequence.csv"
  ),
  row.names = FALSE
)
############################################################
# SUMMARY
############################################################
cat("\n")
cat("=====================================\n")
cat("DONE:", SITE, "- WHOLE ECOSYSTEM NETWORK\n")
cat("Nodes:", vcount(stool.ig), "\n")
cat("Edges:", ecount(stool.ig), "\n")
cat("=====================================\n")

