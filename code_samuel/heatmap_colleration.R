############################################################
## GENUS-LEVEL CORRELATION HEATMAP — Grara
## X = Soil variables (factor)
## Y = Genus
############################################################

rm(list = ls())

############################################################
## 1️⃣ LIBRARIES
############################################################
suppressPackageStartupMessages({
  library(phyloseq)
  library(tidyverse)
  library(psych)
  library(ComplexHeatmap)
  library(circlize)
  library(fs)
  library(glue)
})

############################################################
## 2️⃣ PATHS
############################################################
base_path <- "/home/bio/Genomics/dada2_github/bulbul/samuel"
setwd(base_path)

ps_file  <- "phyloseq_genus_res_merged_SiteRenamed.rds"
env_file <- "Soil_Physico_Chemical.csv"

res_path <- file.path(base_path, "result_and_plot", "Correlation_Grara_Taxonomy")
dir_create(res_path)

ps <- readRDS(ps_file)

############################################################
## 3️⃣ FILTER GRARA
############################################################
ps <- subset_samples(ps, Ecosystem == "Grara")
ps <- prune_taxa(taxa_sums(ps) > 0, ps)

############################################################
## 4️⃣ MATCH SOIL DATA
############################################################
env_data <- read.csv(env_file, sep = "\t", stringsAsFactors = FALSE, check.names = FALSE)
env_data <- env_data %>% filter(Ecosystem == "Grara")
env_data[env_data == "< LQ"] <- NA

env_data <- env_data %>%
  mutate(across(-c(ID, Ecosystem, Site), ~ as.numeric(gsub(",", ".", .))))

rownames(env_data) <- trimws(env_data$ID)

meta_df <- as(sample_data(ps), "data.frame")
meta_df$Sample <- rownames(meta_df)
meta_df$Exp_ID <- trimws(meta_df$Exp_ID)

common_ids <- intersect(meta_df$Exp_ID, rownames(env_data))
meta_df <- meta_df %>% filter(Exp_ID %in% common_ids)
ps <- prune_samples(meta_df$Sample, ps)

soil_df <- env_data[meta_df$Exp_ID, ]
soil_numeric <- soil_df %>% select(where(is.numeric))

colnames(soil_numeric) <- colnames(soil_numeric) %>%
  gsub(" \\(.*?\\)", "", .) %>%
  gsub("%", "", .) %>%
  gsub("[/ -]", "_", .)

soil_scaled <- as.data.frame(scale(soil_numeric))

############################################################
## 5️⃣ HARMONIZE TAXONOMY
############################################################
tax_df <- as.data.frame(tax_table(ps))
tax_df$Genus <- as.character(tax_df$Genus)

dup_genera <- unique(tax_df$Genus[duplicated(tax_df$Genus)])

for(g in dup_genera){
  idx <- which(tax_df$Genus == g)
  ref_row <- tax_df[idx[1], ]
  tax_df[idx, c("Kingdom","Phylum","Class","Order","Family")] <-
    ref_row[c("Kingdom","Phylum","Class","Order","Family")]
}

tax_table(ps) <- as.matrix(tax_df)

############################################################
## 6️⃣ AGGLOMERATE TO GENUS
############################################################
ps_genus <- tax_glom(ps, taxrank = "Genus")

# Replace taxa_names with genus names
genus_names <- as.character(tax_table(ps_genus)[,"Genus"])
taxa_names(ps_genus) <- genus_names

# Confirm uniqueness
stopifnot(sum(duplicated(taxa_names(ps_genus))) == 0)

############################################################
## 7️⃣ SELECT TOP 30 GENERA
############################################################
top_taxa <- names(sort(taxa_sums(ps_genus), decreasing = TRUE))[1:30]
ps_top   <- prune_taxa(top_taxa, ps_genus)

otu_mat <- as.data.frame(t(otu_table(ps_top)))

############################################################
## 8️⃣ CORRELATION
############################################################
cor_res <- psych::corr.test(
  soil_scaled,
  otu_mat,
  method = "spearman",
  adjust = "fdr"
)

cor_mat <- cor_res$r
p_mat   <- cor_res$p

############################################################
## IMPORTANT: TRANSPOSE MATRIX
## We want:
##   Rows = Genus
##   Columns = Soil variables
############################################################
cor_mat <- t(cor_mat)
p_mat   <- t(p_mat)

############################################################
## 9️⃣ SIGNIFICANCE STARS
############################################################
stars <- matrix("", nrow = nrow(p_mat), ncol = ncol(p_mat))
stars[p_mat < 0.05]  <- "*"
stars[p_mat < 0.01]  <- "**"
stars[p_mat < 0.001] <- "***"

############################################################
## 10️⃣ HEATMAP
############################################################
col_fun <- colorRamp2(
  c(-1, 0, 1),
  c("#313695", "white", "#a50026")
)

############################################################
## SAVE AS PDF
############################################################

pdf(file.path(res_path, "Grara_Genus_Soil_Correlation.pdf"),
    width = 12, height = 10)

Heatmap(
  cor_mat,
  name = "Spearman Rho",
  col = col_fun,
  cluster_rows = TRUE,
  cluster_columns = FALSE,
  row_title = "Genus",
  column_title = "Soil Variables",
  rect_gp = gpar(col = "white", lwd = 1),
  cell_fun = function(j, i, x, y, width, height, fill) {
    grid.text(stars[i, j], x, y,
              gp = gpar(fontsize = 12, fontface = "bold"))
  },
  column_names_gp = gpar(fontsize = 10),
  row_names_gp = gpar(fontsize = 9)
)

dev.off()

############################################################
## SAVE AS PNG (High Resolution)
############################################################

png(file.path(res_path, "Grara_Genus_Soil_Correlation.png"),
    width = 12, height = 10,
    units = "in",
    res = 300)   # 300 dpi publication quality

Heatmap(
  cor_mat,
  name = "Spearman Rho",
  col = col_fun,
  cluster_rows = TRUE,
  cluster_columns = FALSE,
  row_title = "Genus",
  column_title = "Soil Variables",
  rect_gp = gpar(col = "white", lwd = 1),
  cell_fun = function(j, i, x, y, width, height, fill) {
    grid.text(stars[i, j], x, y,
              gp = gpar(fontsize = 12, fontface = "bold"))
  },
  column_names_gp = gpar(fontsize = 10),
  row_names_gp = gpar(fontsize = 9)
)

dev.off()

message(glue("Genus-level correlation plots saved (PDF + PNG) in: {res_path}"))

message(glue("Genus-level correlation plot saved in: {res_path}"))