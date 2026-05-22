#!/usr/bin/env Rscript
############################################################
## Core microbiome — FINAL VERSION (Global Top20)
############################################################

## ===============================
## 0. USER PARAMETERS
## ===============================
TAX_LEVEL  <- "Genus"
DETECTION  <- 0.001
PREVALENCE <- 0.5
YEAR       <- "First year"

## ===============================
## COLORS (YOUR PALETTE)
## ===============================
base_cols <- c(
  "#E31A1C","#1F78B4","#33A02C","#FF7F00","#6A3D9A",
  "#E7298A","#E6AB02","#17BECF","#D95F02","#733635",
  "#A6761D","#666666","#F781BF","#A6CEE3","#A6D854",
  "#FDBF6F","#CAB2D6","#1B9E77","#FB9A99","#B2DF8A",
  "#8DA0CB","#B56917","#FFD92F","#66C2A5","#FC8D62",
  "#7570B3","#377EB8","#A65628","#B303B3","#996EA3"
)
extra_cols <- c(
  "#56B4E9", # Sky Blue (Brighter than your current blues)
  "#009E73", # Bluish Green (Very distinct from your olive greens)
  "#F0E442", # Bright Yellow (High visibility)
  "#0072B2", # Deep Royal Blue
  "#D55E00", # Vermillion
  "#CC79A7", # Reddish Purple
  "#4B0082", # Indigo (Deep dark purple)
  "#ADFF2F", # Green Yellow (Neon pop)
  "#808000"  # Olive (Deep mustard-green)
)

# Combined Vector
base_cols <- c(base_cols, extra_cols)
## ===============================
## LIBRARIES
## ===============================
suppressPackageStartupMessages({
  library(fs)
  library(phyloseq)
  library(microbiome)
  library(tidyverse)
  library(ggplot2)
})

## ===============================
## PATH
## ===============================
path <- "/home/bio/Genomics/dada2_github/salma_harmala/ITS/results"
setwd(path)

ps <- readRDS("phyloseq_harmala.rds")

outdir <- file.path(path, "..", "result_and_plot", "core_output",
                    gsub(" ", "_", YEAR))
dir_create(outdir)

## ===============================
## CLEAN METADATA
## ===============================
ps <- prune_samples(sample_sums(ps) > 0, ps)

meta <- data.frame(sample_data(ps))
meta$Year <- trimws(meta$Year)
meta$Year <- gsub("Fisrt year", "First year", meta$Year)
# meta <- meta[meta$Compartment != "Seeds", ]
meta$Compartment <- trimws(meta$Compartment)
meta$Compartment <- factor(meta$Compartment,
                           levels = c("Soil","Roots","Shoots"))

sample_data(ps) <- meta

## ===============================
## SUBSET YEAR
## ===============================
ps <- subset_samples(ps, Year == YEAR)
ps <- prune_samples(sample_sums(ps) > 1000, ps)

cat("\n📊 Samples per compartment:\n")
print(table(sample_data(ps)$Compartment))

## ===============================
## TAX AGGLOMERATION
## ===============================
ps_tax <- tax_glom(ps, taxrank = TAX_LEVEL, NArm = TRUE)

tx <- as.data.frame(tax_table(ps_tax))
tax_vec <- as.character(tx[[TAX_LEVEL]])
tax_vec[is.na(tax_vec) | tax_vec == ""] <- paste0("Unclassified_", TAX_LEVEL)
taxa_names(ps_tax) <- make.unique(tax_vec)

## ===============================
## HELPER
## ===============================
.mean_comp_for <- function(ps_subset, keep_taxa) {
  mat <- as(otu_table(ps_subset), "matrix")
  if (!taxa_are_rows(ps_subset)) mat <- t(mat)
  mat <- mat[rownames(mat) %in% keep_taxa, , drop = FALSE]
  cs <- colSums(mat); cs[cs == 0] <- 1
  rel <- sweep(mat, 2, cs, "/")
  rowMeans(rel)
}

## ===============================
## CORE ANALYSIS
## ===============================
ps_comp <- microbiome::transform(ps_tax, "compositional")
md <- data.frame(sample_data(ps_comp))

groups <- factor(md$Compartment, levels = c("Soil","Roots","Shoots"))
lvls <- levels(groups)

core_lists <- list()
group_means <- list()

for (lev in lvls) {
  
  cat("\n==", lev, "==\n")
  
  keep_ids <- rownames(md)[groups == lev]
  cat("Samples:", length(keep_ids), "\n")
  
  if (length(keep_ids) == 0) next
  
  ps_g <- prune_samples(keep_ids, ps_comp)
  
  if (ntaxa(ps_g) == 0 || sum(otu_table(ps_g)) == 0) {
    cat("❌ No taxa\n")
    next
  }
  
  core_taxa <- core_members(ps_g,
                            detection = DETECTION,
                            prevalence = PREVALENCE)
  
  cat("Core taxa:", length(core_taxa), "\n")
  
  if (length(core_taxa) == 0) next
  
  mean_rel <- .mean_comp_for(ps_g, core_taxa)
  mean_rel <- mean_rel / sum(mean_rel)
  
  core_lists[[lev]] <- core_taxa
  group_means[[lev]] <- mean_rel
  
  write.csv(
    tibble(Taxon = names(mean_rel),
           MeanRelativeAbundance = mean_rel),
    file.path(outdir,
              paste0("core_", TAX_LEVEL, "_", YEAR, "_", lev, ".csv")),
    row.names = FALSE
  )
}

## ===============================
## UNION + INTERSECTION
## ===============================
union_taxa <- unique(unlist(core_lists))
inter_taxa <- Reduce(intersect, core_lists)

write.csv(data.frame(Taxon = union_taxa),
          file.path(outdir, "core_union.csv"),
          row.names = FALSE)

write.csv(data.frame(Taxon = inter_taxa),
          file.path(outdir, "core_intersection.csv"),
          row.names = FALSE)

## ===============================
## LONG FORMAT
## ===============================
core_long <- bind_rows(lapply(names(group_means), function(l) {
  tibble(
    Compartment = l,
    Taxon = names(group_means[[l]]),
    Abundance = group_means[[l]]
  )
}))

## ===============================
## GLOBAL TOP 30
## ===============================
top20 <- core_long %>%
  group_by(Taxon) %>%
  summarise(total = sum(Abundance), .groups = "drop") %>%
  arrange(desc(total)) %>%
  dplyr::slice(1:30) %>%
  pull(Taxon)

write.csv(data.frame(Taxon = top20),
          file.path(outdir, "top20_taxa.csv"),
          row.names = FALSE)

core_long$Taxon2 <- ifelse(core_long$Taxon %in% top20,
                           core_long$Taxon, "Other")

core_long <- core_long %>%
  group_by(Compartment, Taxon2) %>%
  summarise(Abundance = sum(Abundance), .groups = "drop")


## ===============================
## GLOBAL ORDER + OTHER LAST
## ===============================
tax_order <- core_long %>%
  group_by(Taxon2) %>%
  summarise(total = sum(Abundance), .groups = "drop") %>%
  arrange(desc(total)) %>%
  pull(Taxon2)

# move "Other" to LAST
tax_order <- c(setdiff(tax_order, "Other"), "Other")

core_long$Taxon2 <- factor(core_long$Taxon2, levels = tax_order)

## ===============================
## COLORS
## ===============================
pal <- setNames(rep("grey70", length(tax_order)), tax_order)

top_taxa <- setdiff(tax_order, "Other")
pal[top_taxa] <- base_cols[seq_along(top_taxa)]


## ===============================
## NATURE-STYLE PLOT
## ===============================

p <- ggplot(core_long,
            aes(x = Compartment,
                y = Abundance,
                fill = Taxon2)) +
  
  geom_bar(
    stat = "identity",
    width = 0.88   # 🔥 thicker bars / smaller gaps
  ) +
  
  scale_fill_manual(
    values = pal,
    breaks = tax_order,
    name = TAX_LEVEL
  ) +
  
  scale_x_discrete(
    expand = c(0.22, 0.08)   # 🔥 remove side spacing
  ) +
  
  scale_y_continuous(
    limits = c(0,1),
    expand = c(0,0)
  ) +
  
  labs(
    x = "Compartment",
    y = "Relative abundance"
  ) +
  
  theme_classic(base_size = 16) +
  
  theme(
    
    ####################################################
    # AXES
    ####################################################
    axis.title = element_text(
      face = "bold",
      colour = "black",
      size = 18
    ),
    
    axis.text = element_text(
      face = "bold",
      colour = "black",
      size = 15
    ),
    
    axis.line = element_line(
      colour = "black",
      linewidth = 0.9
    ),
    
    axis.ticks = element_line(
      colour = "black",
      linewidth = 0.8
    ),
    
    axis.ticks.length = unit(0.2, "cm"),
    
    ####################################################
    # LEGEND
    ####################################################
    legend.title = element_text(
      face = "bold.italic",
      colour = "black",
      size = 18
    ),
    
    legend.text = element_text(
      face = "bold.italic",
      colour = "black",
      size = 15
    ),
    
    legend.key.size = unit(0.7, "cm"),
    legend.spacing.y = unit(0.08, "cm"),
    
    ####################################################
    # PANEL / BACKGROUND
    ####################################################
    panel.background = element_blank(),
    plot.background  = element_blank(),
    
    ####################################################
    # REMOVE GRID
    ####################################################
    panel.grid = element_blank(),
    
    ####################################################
    # MARGINS
    ####################################################
    plot.margin = margin(5,5,5,5)
  )

print(p)

## ===============================
## SAVE
## ===============================

ggsave(
  file.path(outdir,
            paste0("core_composition_", TAX_LEVEL, "_",
                   gsub(" ", "_", YEAR), "_NatureStyle.png")),
  p,
  width = 10,
  height = 5.5,
  dpi = 600,
  bg = "white"
)

ggsave(
  file.path(outdir,
            paste0("core_composition_", TAX_LEVEL, "_",
                   gsub(" ", "_", YEAR), ".png")),
  p, width = 9, height = 5
)

