############################################################
# SPEARMAN NETWORK — PLOT PROJECT (MANUAL)
############################################################

suppressPackageStartupMessages({
  library(phyloseq)
  library(microbiome)
  library(tidyverse)
  library(igraph)
  library(Hmisc)
  library(fs)
  library(ggraph)
  library(ggrepel)
})

############################################################
# 🔥 PARAMETERS (EDIT HERE)
############################################################
PLOT <- "P4"   # 🔥 change: P2 / P3 / P4

r_threshold <- 0.5
p_threshold <- 0.1
number_of_asv <- 100

############################################################
# COLORS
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
base_path <- "/home/bio/Genomics/dada2_github/prof_hirich_asari/anas_16s_results/dada2"
setwd(base_path)

ps <- readRDS("phyloseq_anas_clean.rds")

netpath <- file.path(base_path,
                     "..","result_and_plot","spearman_network_plot",
                     PLOT)
dir_create(netpath)

############################################################
# CLEAN METADATA
############################################################
meta <- data.frame(sample_data(ps))
meta$Plot <- trimws(meta$Plot)
sample_data(ps) <- meta

############################################################
# 🔥 SUBSET TO ONE PLOT
############################################################
ps <- subset_samples(ps, Plot == PLOT)

############################################################
# FILTER
############################################################
ps <- prune_samples(sample_sums(ps) > 500, ps)
ps <- prune_taxa(taxa_sums(ps) > 10, ps)

if(nsamples(ps) < 5){
  stop("❌ Too few samples")
}

############################################################
# CLEAN TAXONOMY
############################################################
tax_mat <- as.data.frame(tax_table(ps))

for(rank in c("Phylum","Family","Genus")){
  tax_mat[[rank]][is.na(tax_mat[[rank]]) | tax_mat[[rank]]==""] <- "Unassigned"
}

tax_table(ps) <- tax_table(as.matrix(tax_mat))

############################################################
# COMPOSITIONAL
############################################################
physeq_obj <- microbiome::transform(ps, "compositional")

############################################################
# TOP ASVs
############################################################
asv_table <- as.data.frame(otu_table(physeq_obj))
if(!taxa_are_rows(physeq_obj)) asv_table <- t(asv_table)

top_asvs <- names(sort(rowSums(asv_table), decreasing=TRUE))[1:number_of_asv]
physeq_top <- prune_taxa(top_asvs, physeq_obj)

mat <- t(otu_table(physeq_top))

############################################################
# SPEARMAN
############################################################
cor_res <- rcorr(as.matrix(mat), type="spearman")

cor_mat <- cor_res$r
p_mat   <- cor_res$P

diag(cor_mat) <- 0
diag(p_mat)   <- 1

p_adj <- matrix(p.adjust(p_mat, method="fdr"), nrow=nrow(p_mat))

############################################################
# FILTER
############################################################
adj <- cor_mat
adj[p_adj > p_threshold | cor_mat < r_threshold] <- 0
adj[is.na(adj)] <- 0
adj[adj < 0] <- 0
diag(adj) <- 0

############################################################
# 🔍 CHECK BEFORE GRAPH
############################################################
cat("Non-zero edges:", sum(adj != 0), "\n")

############################################################
# GRAPH
############################################################
g <- graph_from_adjacency_matrix(adj, mode="undirected", weighted=TRUE)

deg <- igraph::degree(g)
g <- igraph::delete_vertices(g, which(deg == 0))

if(vcount(g) < 3 || ecount(g) < 2){
  stop("❌ Network too small after filtering")
}

############################################################
# Zi-Pi
############################################################
modules <- cluster_fast_greedy(g)
V(g)$module <- membership(modules)

deg <- igraph::degree(g)

Zi <- rep(0, vcount(g))
for(m in unique(V(g)$module)){
  idx <- which(V(g)$module == m)
  k <- deg[idx]
  Zi[idx] <- ifelse(sd(k)==0,0,(k-mean(k))/sd(k))
}

Pi <- sapply(seq_len(vcount(g)), function(i){
  k_i <- igraph::degree(g, v = i)
  if(k_i==0) return(0)
  neigh <- neighbors(g,i)
  tab <- table(V(g)$module[neigh])
  1 - sum((tab/k_i)^2)
})

V(g)$Zi <- Zi
V(g)$Pi <- Pi

V(g)$role <- "Peripheral"
V(g)$role[Zi > 2.5 & Pi <= 0.62] <- "Module hub"
V(g)$role[Zi <= 2.5 & Pi > 0.62] <- "Connector"
V(g)$role[Zi > 2.5 & Pi > 0.62] <- "Network hub"

############################################################
# TAXONOMY
############################################################
tax_df <- as.data.frame(tax_table(physeq_top))
tax_df$ASV <- rownames(tax_df)

V(g)$Phylum <- tax_df[match(V(g)$name, tax_df$ASV),"Phylum"]
V(g)$Phylum[is.na(V(g)$Phylum)] <- "Unassigned"

############################################################
# EXPORT
############################################################
write.csv(as_data_frame(g,"edges"),
          file.path(netpath,"edges.csv"), row.names=FALSE)

write.csv(data.frame(
  ASV=V(g)$name,
  module=V(g)$module,
  degree=deg,
  Zi=Zi,
  Pi=Pi,
  role=V(g)$role,
  Phylum=V(g)$Phylum
), file.path(netpath,"nodes_full.csv"), row.names=FALSE)

############################################################
# PLOT
############################################################
V(g)$label <- ifelse(
  V(g)$role %in% c("Connector","Module hub","Network hub"),
  V(g)$name, NA
)

cols <- setNames(
  rep(top_30_distinct, length.out=length(unique(V(g)$Phylum))),
  unique(V(g)$Phylum)
)

shape_map <- c(
  "Peripheral"=16,
  "Connector"=15,
  "Module hub"=17,
  "Network hub"=18
)

p <- ggraph(g, layout="fr") +
  geom_edge_link(color="grey85") +
  geom_node_point(aes(color=Phylum, shape=role), size=3) +
  geom_node_text(aes(label=label), repel=TRUE, size=3) +
  scale_color_manual(values=cols) +
  scale_shape_manual(values=shape_map) +
  ggtitle(paste("Spearman Network —", PLOT)) +
  theme_void()

ggsave(file.path(netpath,"network_Phylum.png"),
       p, width=8, height=5, dpi=300)

print(p)

cat("\n✅ Network DONE:", PLOT, "\n")
