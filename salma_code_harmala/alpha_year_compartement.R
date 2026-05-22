############################################################
# HARMALA — ALPHA DIVERSITY (FIXED + CLEAN)
############################################################

rm(list = ls())

############################################################
# LIBRARIES
############################################################
suppressPackageStartupMessages({
  library(tidyverse)
  library(fs)
  library(phyloseq)
  library(vegan)
  library(EasyStat)
  library(ggsignif)
})

############################################################
# THEME
############################################################
mytheme1 = theme_bw() + theme(
  panel.background=element_blank(),
  panel.grid=element_blank(),
  legend.position="right",
  legend.title=element_blank(),
  legend.background=element_blank(),
  legend.key=element_blank(),
  plot.title=element_text(hjust=0.5, face="bold"),
  axis.title.y=element_text(face="bold", size=13),
  axis.title.x=element_text(face="bold", size=13),
  axis.text=element_text(face="bold"),
  axis.text.x=element_text(angle=0, face="bold"),
  axis.text.y=element_text(face="bold")
)

############################################################
# COLORS
############################################################
comp_colors <- c(
  "Roots"  = "#0072B2",
  "Shoots" = "#009E73",
  "Soil"   = "#AF1C00"
)

############################################################
# PATH + DATA
############################################################
path <- "/home/bio/Genomics/dada2_github/salma_harmala/ITS/results"
setwd(path)

ps <- readRDS("phyloseq_harmala.rds")

YEAR <- "Second year"

############################################################
# CLEAN METADATA
############################################################
meta <- data.frame(sample_data(ps))

meta$Year <- trimws(meta$Year)
meta$Year <- gsub("Fisrt year", "First year", meta$Year)
meta$Compartment <- trimws(meta$Compartment)

meta <- meta[meta$Compartment != "Seeds", ]

ps <- prune_samples(rownames(meta), ps)
sample_data(ps) <- meta

############################################################
# SUBSET YEAR
############################################################
ps <- subset_samples(ps, Year == YEAR)

############################################################
# OUTPUT PATHS
############################################################
result_path <- file.path(path, "..", "result_and_plot", "Base_diversity")
dir_create(result_path)

alppath <- file.path(result_path, paste0("alpha_", gsub(" ", "_", YEAR)))
dir_create(alppath)

############################################################
# GROUP
############################################################
sample_data(ps)$Group <- trimws(sample_data(ps)$Compartment)

############################################################
# FILTER LOW DEPTH (IMPORTANT)
############################################################
ps <- prune_samples(sample_sums(ps) > 1000, ps)

cat("\n📊 Samples per compartment:\n")
print(table(sample_data(ps)$Group))

############################################################
# AXIS ORDER
############################################################
axis_order <- c("Soil","Roots","Shoots")

############################################################
# ❌ NO RAREFACTION (ROBUST)
############################################################
ps11 <- ps

####################################################################################
# ALPHA METRICS — BULLETPROOF FIX
####################################################################################

# Force OTU extraction safely
otu <- as.data.frame(phyloseq::otu_table(ps11))

# Convert to matrix
otu <- as.matrix(otu)

# 🔥 FORCE orientation: samples MUST be rows
if (ncol(otu) == nsamples(ps11)) {
  otu <- t(otu)
}

# Check
cat("OTU dim:", dim(otu), "\n")
cat("Samples:", nsamples(ps11), "\n")

# 🚨 HARD CHECK
if (nrow(otu) != nsamples(ps11)) {
  stop("❌ OTU orientation still wrong — check phyloseq object")
}

# Remove zero samples
otu <- otu[rowSums(otu) > 0, ]

# Diversity (SAFE)
Shannon     <- vegan::diversity(otu, index = "shannon")
Simpson     <- vegan::diversity(otu, index = "simpson")
Inv_Simpson <- vegan::diversity(otu, index = "invsimpson")

S <- vegan::specnumber(otu)

# Protect against log(0)
Pielou_evenness  <- Shannon / log(pmax(S, 1))
Simpson_evenness <- Inv_Simpson / pmax(S, 1)

est <- vegan::estimateR(otu)

# SAFE extraction
Richness <- est["S.obs", ]
Chao1    <- est["S.chao1", ]
ACE      <- est["S.ACE", ]

# FINAL CHECK
cat(length(Shannon), length(Simpson), length(Richness), "\n")

# Build report
report <- data.frame(
  Shannon = Shannon,
  Simpson = Simpson,
  Inv_Simpson = Inv_Simpson,
  Pielou_evenness = Pielou_evenness,
  Simpson_evenness = Simpson_evenness,
  Richness = Richness,
  Chao1 = Chao1,
  ACE = ACE
)
############################################################
# MERGE METADATA
############################################################
meta_df <- data.frame(sample_data(ps11))

alp <- cbind(meta_df[rownames(report), ], report)

############################################################
# STATS
############################################################
data <- data.frame(
  ID = 1:nrow(alp),
  group = alp$Group,
  Shannon = alp$Shannon,
  Simpson = alp$Simpson,
  Richness = alp$Richness,
  Chao1 = alp$Chao1
)

result <- EasyStat::MuiaovMcomper2(data = data, num = c(3:6))

write.csv(result,
          file.path(alppath, paste0("alpha_letters_", gsub(" ", "_", YEAR), ".csv")),
          row.names = FALSE)

############################################################
# P-VALUES
############################################################
metrics <- c("Shannon","Inv_Simpson","Pielou_evenness",
             "Simpson_evenness","Richness","Chao1","ACE")

pval_table <- map_df(metrics, function(metric){
  mod <- aov(as.formula(paste(metric, "~ Group")), data = alp)
  tibble(
    Metric = metric,
    Overall_p = summary(mod)[[1]]["Group","Pr(>F)"]
  )
})

write.csv(pval_table,
          file.path(alppath, paste0("alpha_pvalues_", gsub(" ", "_", YEAR), ".csv")),
          row.names = FALSE)

############################################################
# BOXPLOT
############################################################

result1 <- EasyStat::FacetMuiPlotresultBox(
  data = data,
  num = c(3:6),
  result = result,
  sig_show ="abc",
  ncol = 4
)

############################################################
# REMOVE ORIGINAL POINT LAYERS
############################################################
p_base <- result1[[1]]

# keep only non-point layers
keep_layers <- !sapply(p_base$layers, function(x) {
  inherits(x$geom, "GeomPoint")
})

p_base$layers <- p_base$layers[keep_layers]

############################################################
# FINAL NATURE-STYLE PLOT
############################################################

p <- p_base +
  
  ##########################################################
# COLORS
##########################################################
scale_fill_manual(values = comp_colors) +
  
  ##########################################################
# REMOVE LEFT PADDING BUT KEEP SMALL SPACE
##########################################################
scale_x_discrete(
  limits = axis_order,
  expand = expansion(add = c(1, 0.5))
) +
  
  ##########################################################
# CUSTOM JITTER
##########################################################
geom_jitter(
  width = 0.12,
  size = 1.4,
  alpha = 0.75,
  colour = "black"
) +
  
  ##########################################################
# LABELS
##########################################################
labs(
  title = paste("Alpha diversity —", YEAR),
  x = NULL,
  y = NULL
) +
  
  ##########################################################
# THEME
##########################################################
theme_classic(base_size = 16) +
  
  theme(
    
    ########################################################
    # TITLE
    ########################################################
    plot.title = element_text(
      hjust = 0.5,
      face = "bold",
      colour = "black",
      size = 20
    ),
    
    ########################################################
    # FACET TITLES
    ########################################################
    strip.text = element_text(
      face = "bold",
      colour = "black",
      size = 16
    ),
    
    strip.background = element_blank(),
    
    ########################################################
    # REMOVE X TEXT ONLY
    ########################################################
    axis.text.x = element_blank(),
    axis.ticks.x = element_blank(),
    
    ########################################################
    # KEEP Y TEXT
    ########################################################
    axis.text.y = element_text(
      face = "bold",
      colour = "black",
      size = 14
    ),
    
    ########################################################
    # AXIS LINES
    ########################################################
    axis.line = element_line(
      colour = "black",
      linewidth = 0.9
    ),
    
    axis.ticks = element_line(
      colour = "black",
      linewidth = 0.8
    ),
    
    axis.ticks.length = unit(0.2, "cm"),
    
    ########################################################
    # LEGEND
    ########################################################
    legend.position = "right",
    
    legend.title = element_blank(),
    
    legend.text = element_text(
      face = "bold",
      colour = "black",
      size = 14
    ),
    
    legend.key = element_blank(),
    
    ########################################################
    # CLEAN PANEL
    ########################################################
    panel.grid = element_blank(),
    
    ########################################################
    # MORE SPACE BETWEEN METRICS
    ########################################################
    panel.spacing = unit(1.5, "lines"),
    
    ########################################################
    # OUTER MARGINS
    ########################################################
    plot.margin = margin(5, 5, 5, 5)
  )

print(p)

############################################################
# SAVE
############################################################

ggsave(
  file.path(alppath,
            paste0("alpha_boxplot_",
                   gsub(" ", "_", YEAR),
                   "_NatureStyle.png")),
  p,
  width = 11,
  height = 5,
  dpi = 600,
  bg = "white"
)

############################################################
# SAVE TABLE
############################################################
write.csv(alp,
          file.path(alppath, paste0("alpha_table_", gsub(" ", "_", YEAR), ".csv")),
          row.names = TRUE)

cat("\n✅ DONE — CLEAN ALPHA PIPELINE\n")