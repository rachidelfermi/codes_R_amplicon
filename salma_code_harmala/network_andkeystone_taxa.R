############################################################
# HARMALA NETWORK – SPIEC-EASI + ZiPi
############################################################

# ==========================================================
library(phyloseq)
library(ggClusterNet)
library(igraph)
library(WGCNA)
library(tidyverse)
library(fs)
library(pulsar)
library(ggnewscale)
library(dplyr)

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
YEAR <- "Second year"


ps <- subset_samples(ps, Year == YEAR)


ps <- prune_samples(sample_sums(ps) > 50, ps)
ps <- prune_taxa(taxa_sums(ps) > 10, ps)

############################################################
# OUTPUT
############################################################
out_root <- file.path(base_path, "..","result_and_plot/ggcluster_network",
                     paste0(gsub(" ", "_", YEAR)))
dir_create(out_root)

# Use Sample_type as grouping variable
sample_data(ps)$Group <- sample_data(ps)$Compartment

gnum <- length(unique(sample_data(ps)$Group))

# ==========================================================
# 2. NETWORK ANALYSIS 1 (network.2)
# ==========================================================
net2_path <- file.path(out_root, "network2")
dir_create(net2_path)
source("/home/bio/Genomics/dada2_github/EasyMicrobiomeR/network_function/network.2.modified.R")
res_net2 <- network.2.modified (
  ps = ps,
  N = 500,
  big = TRUE,
  maxnode = 8,
  select_layout = TRUE,
  layout_net = "model_maptree2",
  r.threshold = 0.8,
  p.threshold = 0.05,
  method = "spearman",
  label = FALSE,
  path = net2_path,   # <-- IMPORTANT
  zipi = TRUE,
  ncol = gnum,
  nrow = 1,
  fill = "Phylum"
)

# Export metrics
write.csv(res_net2[[2]],
          file.path(net2_path, "network_metrics.csv"),
          row.names = FALSE)

p4_1 = res_net2[[1]] + mytheme1

# Comparison of network parameters for all samples
data = res_net2[[2]]

plotname1 = paste(net2_path,"/network_all.pdf",sep = "")
ggsave(plotname1, p4_1,width = 6*gnum,height = 6,limitsize = FALSE)

# plotname1 = paste(netpath,"/network_all.jpg",sep = "")
# ggsave(plotname1, p4_1,width = 16*gnum,height = 16)

tablename <- paste(net2_path,"/co-occurrence_Grobel_net",".csv",sep = "")
write.csv(data,tablename)

# Network comparison for all samples
p4_2 = res_net2[[3]] + 
  scale_fill_brewer(palette = "Paired") +
  mytheme1

plotname1 = paste(net2_path,"/network_all_cover.pdf",sep = "")
ggsave(plotname1, p4_2,width = 10*gnum,height = 10,limitsize = FALSE)

# ==========================================================
# 3. NETWORK ANALYSIS 2 (igraph version)
# ==========================================================
source("/home/bio/Genomics/dada2_github/EasyMicrobiomeR/network_function/network.i.modified.R")
neti_path <- file.path(out_root, "network_igraph")
dir_create(neti_path)

res_neti <- network.i.modified(
  ps = ps,
  N = 500,
  r.threshold = 0.8,
  p.threshold = 0.05,
  method = "spearman",
  big = TRUE,
  select_layout = TRUE,
  layout_net = "model_igraph2",
  label = FALSE,
  path = neti_path,   # <-- IMPORTANT
  zipi = FALSE,
  ncol = gnum,
  nrow = 1
)

write.csv(res_neti[[2]],
          file.path(neti_path, "network_igraph_metrics.csv"),
          row.names = FALSE)

# ==========================================================
# 4. MODULE COMPARISON BETWEEN COMPARTMENTS
# ==========================================================
mod_path <- file.path(out_root, "module_comparison")
dir_create(mod_path)
source("/home/bio/Genomics/dada2_github/EasyMicrobiomeR/network_function/module.compare.m.modified.R")
mod_comp <- module.compare.m(
  ps = ps,
  Top = 500,
  degree = TRUE,
  zipi = T,
  r.threshold = 0.8,
  p.threshold = 0.05,
  method = "spearman",
  padj = FALSE,
  n = 3
)

ggsave(file.path(mod_path, "module_compare_plot.pdf"),
       mod_comp[[1]], width = 8, height = 8)

write.csv(mod_comp[[2]],
          file.path(mod_path, "module_otu.csv"),
          row.names = FALSE)

write.csv(mod_comp[[3]],
          file.path(mod_path, "module_compare_groups.csv"),
          row.names = FALSE)

# ==========================================================
# 5. STABILITY ANALYSIS
# ==========================================================
stab_path <- file.path(out_root, "stability")
dir_create(stab_path)

# Random removal
rob_r <- Robustness.Random.removal(
  ps = ps,
  Top = 500,
  r.threshold = 0.8,
  p.threshold = 0.05,
  method = "spearman"
)

ggsave(file.path(stab_path, "robustness_random.pdf"),
       rob_r[[1]], width = 8, height = 4)

write.csv(rob_r[[2]],
          file.path(stab_path, "robustness_random.csv"),
          row.names = FALSE)

# Targeted removal
rob_t <- Robustness.Targeted.removal(
  ps = ps,
  Top = 500,
  degree = TRUE,
  zipi = FALSE,
  r.threshold = 0.8,
  p.threshold = 0.05,
  method = "spearman"
)

ggsave(file.path(stab_path, "robustness_targeted.pdf"),
       rob_t[[1]], width = 8, height = 4)

write.csv(rob_t[[2]],
          file.path(stab_path, "robustness_targeted.csv"),
          row.names = FALSE)

# Vulnerability
vul <- Vulnerability.micro(
  ps = ps,
  Top = 500,
  degree = TRUE,
  zipi = FALSE,
  r.threshold = 0.8,
  p.threshold = 0.05,
  method = "spearman"
)

ggsave(file.path(stab_path, "vulnerability.pdf"),
       vul[[1]], width = 5, height = 4)

write.csv(vul[[2]],
          file.path(stab_path, "vulnerability.csv"),
          row.names = FALSE)

# Negative edge ratio
neg <- negative.correlation.ratio(
  ps = ps,
  Top = 500,
  degree = TRUE,
  zipi = FALSE,
  r.threshold = 0.8,
  p.threshold = 0.05,
  method = "spearman"
)

ggsave(file.path(stab_path, "negative_ratio.pdf"),
       neg[[1]], width = 4, height = 4)

write.csv(neg[[2]],
          file.path(stab_path, "negative_ratio.csv"),
          row.names = FALSE)

# Natural connectivity
nat <- natural.con.microp(
  ps = ps,
  Top = 500,
  r.threshold = 0.6,
  p.threshold = 0.05,
  method = "spearman",
  norm = FALSE,
  end = 150,
  start = 0,
  con.method = "pulsar"
)

ggsave(file.path(stab_path, "natural_connectivity.pdf"),
       nat[[1]], width = 5, height = 4)

write.csv(nat[[2]],
          file.path(stab_path, "natural_connectivity.csv"),
          row.names = FALSE)