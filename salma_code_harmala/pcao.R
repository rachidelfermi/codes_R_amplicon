############################################################
# LOAD
############################################################
library(phyloseq)
library(vegan)
library(ggplot2)
library(dplyr)

## ---- KEEP YOUR SOURCES ----
source("/home/bio/Genomics/dada2_github/EasyMicrobiomeR/4.The_best_practice_R_pipeline/function/MicroTest.R")
source("/home/bio/Genomics/dada2_github/EasyMicrobiomeR/4.The_best_practice_R_pipeline/function/pairMicroTest.R")

base_path <- "/home/bio/Genomics/dada2_github/salma_harmala/ITS/results"
setwd(path)
############################################################
# READ
############################################################
ps <- readRDS("phyloseq_harmala.rds")

out_base <- file.path(path,
                      "..",
                      "result_and_plot",
                      "pcoa")
dir.create(out_base, recursive = TRUE, showWarnings = FALSE)

############################################################
# FILTER
############################################################
ps <- prune_samples(sample_sums(ps) > 100, ps)
ps <- prune_taxa(taxa_sums(ps) > 0, ps)

############################################################
# RELATIVE ABUNDANCE
############################################################
ps1_rela <- transform_sample_counts(ps, function(x) x / sum(x))
ps1_rela <- prune_samples(!is.na(sample_sums(ps1_rela)), ps1_rela)

############################################################
# METADATA
############################################################
map <- as.data.frame(sample_data(ps1_rela))

map$Year <- trimws(map$Year)
map$Year <- gsub("Fisrt year", "First year", map$Year)

map$Compartment <- trimws(map$Compartment)
map <- map[map$Compartment != "Seeds", ]
map$Compartment <- case_when(
  grepl("root", map$Compartment, ignore.case = TRUE) ~ "Roots",
  grepl("shoot", map$Compartment, ignore.case = TRUE) ~ "Shoots",
  grepl("soil", map$Compartment, ignore.case = TRUE) ~ "Soil",
  TRUE ~ NA_character_
)

## KEEP YOUR PIPELINE
map$Group <- map$Compartment
sample_data(ps1_rela) <- map

############################################################
# DISTANCE + PCoA
############################################################
dist <- "bray"

unif <- phyloseq::distance(ps1_rela, method = dist, type = "samples")

pcoa <- cmdscale(unif, k = 2, eig = TRUE)

points <- as.data.frame(pcoa$points)
colnames(points) <- c("x", "y")
eig <- pcoa$eig

############################################################
# MERGE METADATA
############################################################
points <- cbind(points, map[match(rownames(points), rownames(map)), ])
points$ID <- rownames(points)

############################################################
# MICROTEST (KEPT)
############################################################
title1 <- MicroTest(ps = ps1_rela, Micromet = "adonis", dist = dist)

############################################################
# PLOT (FIXED LEGEND ONLY)
############################################################
p <- ggplot(points,
            aes(x = x,
                y = y,
                fill = Group,
                color = Group,
                shape = Year)) +
  
  ##########################################################
# POINTS
##########################################################
geom_point(
  alpha = 0.85,
  size = 5.8,      # 🔥 slightly larger
  stroke = 1.4
) +
  
  ##########################################################
# ELLIPSES
##########################################################
stat_ellipse(
  linetype = 2,
  linewidth = 1,
  level = 0.68,
  aes(group = Group, colour = Group)
) +
  
  ##########################################################
# COLORS
##########################################################
scale_fill_manual(values = c(
  "Roots"  = "#0072B2",
  "Shoots" = "#009E73",
  "Soil"   = "#AF1C00"
)) +
  
  scale_color_manual(values = c(
    "Roots"  = "#0072B2",
    "Shoots" = "#009E73",
    "Soil"   = "#AF1C00"
  )) +
  
  ##########################################################
# SHAPES
##########################################################
scale_shape_manual(values = c(21, 24)) +
  
  ##########################################################
# LEGEND
##########################################################
guides(
  fill = guide_legend(
    override.aes = list(
      shape = 21,
      color = "black",
      size = 6
    )
  ),
  color = "none"
) +
  
  ##########################################################
# LABELS
##########################################################
labs(
  x = paste0(
    "PCoA 1 (",
    format(100 * eig[1] / sum(eig), digits = 4),
    "%)"
  ),
  
  y = paste0(
    "PCoA 2 (",
    format(100 * eig[2] / sum(eig), digits = 4),
    "%)"
  ),
  
  title = title1,
  
  fill = "Compartment",
  shape = "Year"
) +
  
  ##########################################################
# THEME
##########################################################
theme_bw() +
  
  theme(
    
    ########################################################
    # TITLE
    ########################################################
    plot.title = element_text(
      face = "bold",
      size = 20,
      colour = "black",
      hjust = 0.5
    ),
    
    ########################################################
    # AXIS TITLES
    ########################################################
    axis.title = element_text(
      face = "bold",
      size = 18,
      colour = "black"
    ),
    
    ########################################################
    # AXIS TEXT
    ########################################################
    axis.text = element_text(
      face = "bold",
      size = 15,
      colour = "black"
    ),
    
    ########################################################
    # LEGEND
    ########################################################
    legend.title = element_text(
      face = "bold",
      size = 16,
      colour = "black"
    ),
    
    legend.text = element_text(
      face = "bold",
      size = 14,
      colour = "black"
    ),
    
    ########################################################
    # PANEL
    ########################################################
    panel.grid = element_blank(),
    
    panel.border = element_rect(
      colour = "black",
      linewidth = 1
    ),
    
    axis.line = element_line(
      colour = "black",
      linewidth = 0.9
    )
  )

print(p)

############################################################
# SAVE
############################################################
file_name <- "PCoA_harmala"

ggsave(file.path(out_base, paste0(file_name, ".png")),
       plot = p, width = 10, height = 8, dpi = 300)

ggsave(file.path(out_base, paste0(file_name, ".jpeg")),
       plot = p, width = 10, height = 8, dpi = 300)

saveRDS(p,
        file.path(out_base, paste0(file_name, ".rds")))

## SAVE MICROTEST RESULT
stat_micro <- data.frame(Result = title1)

write.csv(stat_micro,
          file.path(out_base, paste0(file_name, "_MicroTest.csv")),
          row.names = FALSE)

cat("DONE ✅ saved in:", out_base, "\n")

