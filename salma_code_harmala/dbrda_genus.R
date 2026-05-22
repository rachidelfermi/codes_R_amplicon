############################################################
## PUBLICATION-STYLE RDA — HARMALA ITS (SOIL)
############################################################

rm(list = ls())

############################################################
## 1️⃣ LIBRARIES
############################################################
suppressPackageStartupMessages({
  library(phyloseq)
  library(vegan)
  library(tidyverse)
  library(ggrepel)
  library(glue)
  library(fs)
})

############################################################
## 2️⃣ PATHS
############################################################
base_path <- "/home/bio/Genomics/dada2_github/salma_harmala/dada2"
setwd(base_path)

ps_file  <- "phyloseq_harmala.rds"
env_file <- "/home/bio/Genomics/dada2_github/salma_harmala/dada2/PCC_metadata soil.csv"

res_path <- file.path(base_path, "..", "result_and_plot", "dbRDA_Harmala")
dir_create(res_path)

############################################################
## 3️⃣ LOAD PHYLOSEQ
############################################################
ps <- readRDS(ps_file)

# 🔥 unify sample IDs
sample_names(ps) <- sub(".*_", "", sample_names(ps))

meta <- data.frame(sample_data(ps))
meta$Year <- trimws(meta$Year)
meta$Compartment <- trimws(meta$Compartment)
meta$Year <- gsub("Fisrt year", "First year", meta$Year)

sample_data(ps) <- meta

############################################################
## 4️⃣ FILTER SOIL
############################################################
ps <- subset_samples(ps, Compartment == "Soil")
ps <- prune_samples(sample_sums(ps) > 0, ps)
ps <- prune_taxa(taxa_sums(ps) > 0, ps)

############################################################
## 5️⃣ AGGREGATE TO GENUS
############################################################
ps_genus <- tax_glom(ps, taxrank = "Genus")

genus_names <- as.character(phyloseq::tax_table(ps_genus)[,"Genus"])
genus_names <- gsub("^g__", "", genus_names)
genus_names[is.na(genus_names) | genus_names == ""] <- "Unclassified"

taxa_names(ps_genus) <- make.unique(genus_names)

############################################################
## 6️⃣ SELECT TOP 20 GENERA
############################################################
ps_rel <- transform_sample_counts(ps_genus, function(x) x / sum(x))

top20 <- names(sort(taxa_sums(ps_rel), decreasing = TRUE))[1:20]
ps_top <- prune_taxa(top20, ps_genus)

otu_mat <- as.data.frame(otu_table(ps_top))
if (taxa_are_rows(ps_top)) otu_mat <- t(otu_mat)

############################################################
## 7️⃣ HELLINGER TRANSFORMATION
############################################################
otu_hell <- decostand(otu_mat, method = "hellinger")

############################################################
## 8️⃣ LOAD ENV DATA
############################################################
env_data <- read.delim(env_file, sep = "\t", check.names = FALSE)

env_data[env_data == "< LQ"] <- NA

env_data$ID_clean <- sub(".*_", "", trimws(env_data$ID))
rownames(env_data) <- env_data$ID_clean

env_data <- env_data %>%
  mutate(across(where(is.character),
                ~ suppressWarnings(as.numeric(gsub(",", ".", .)))))

############################################################
## 9️⃣ MATCH SAMPLES
############################################################
rownames(otu_hell) <- sub(".*_", "", rownames(otu_hell))

common_ids <- intersect(rownames(otu_hell), rownames(env_data))

otu_hell <- otu_hell[common_ids, , drop = FALSE]
soil_df  <- env_data[common_ids, , drop = FALSE]

soil_df <- soil_df[match(rownames(otu_hell), rownames(soil_df)), ]

############################################################
## 🔟 STANDARDIZE ENV VARIABLES
############################################################
soil_numeric <- soil_df[, sapply(soil_df, is.numeric)]
soil_numeric <- soil_numeric[, colSums(!is.na(soil_numeric)) > 0]
soil_numeric <- soil_numeric[, apply(soil_numeric, 2, sd, na.rm = TRUE) > 0]

colnames(soil_numeric) <- gsub("[^A-Za-z0-9_]", "_", colnames(soil_numeric))

soil_scaled <- as.data.frame(scale(soil_numeric))

############################################################
## 🔥 MINIMAL COLLINEARITY FIX
############################################################
soil_scaled <- soil_scaled[, !colnames(soil_scaled) %in% c("Clay","Silt"), drop = FALSE]

############################################################
## 11️⃣ RUN RDA (NO VIF)
############################################################
form_rda <- as.formula(
  glue("otu_hell ~ {paste(colnames(soil_scaled), collapse = ' + ')}")
)

rda_res <- rda(form_rda, data = soil_scaled, na.action = na.omit)

############################################################
## 12️⃣ STATS
############################################################
write.csv(as.data.frame(anova(rda_res)),
          file.path(res_path, "RDA_ANOVA_overall.csv"))

write.csv(as.data.frame(anova(rda_res, by = "margin")),
          file.path(res_path, "RDA_ANOVA_marginal.csv"))

############################################################
## 13️⃣ EXPLAINED VARIANCE
############################################################
eig_vals <- rda_res$CCA$eig
percent_explained <- eig_vals / rda_res$tot.chi * 100
pe <- round(percent_explained[1:2], 1)

############################################################
## 14️⃣ SCORES
############################################################
site_scores <- scores(rda_res, display = "sites", scaling = 2) %>%
  as.data.frame() %>%
  rownames_to_column("Sample")

colnames(site_scores)[2:3] <- c("RDA1","RDA2")

meta_df <- data.frame(sample_data(ps_top))
meta_df$Sample <- sample_names(ps_top)

site_scores <- left_join(site_scores, meta_df, by = "Sample")

genus_scores <- scores(rda_res, display = "species", scaling = 2) %>%
  as.data.frame() %>%
  rownames_to_column("Genus")

colnames(genus_scores)[2:3] <- c("RDA1","RDA2")

env_arrows <- scores(rda_res, display = "bp", scaling = 2) %>%
  as.data.frame() %>%
  rownames_to_column("Variable")

colnames(env_arrows)[2:3] <- c("RDA1","RDA2")

############################################################
## 15️⃣ PLOT
############################################################
p_rda <- ggplot() +
  
  geom_point(data = site_scores,
             aes(RDA1, RDA2, color = Year),
             size = 4) +
  
  geom_segment(data = genus_scores,
               aes(x = 0, y = 0, xend = RDA1, yend = RDA2),
               arrow = arrow(length = unit(0.25,"cm")),
               color = "#1f78b4") +
  
  geom_text_repel(data = genus_scores,
                  aes(RDA1, RDA2, label = Genus),
                  color = "#1f78b4") +
  
  geom_segment(data = env_arrows,
               aes(x = 0, y = 0, xend = RDA1, yend = RDA2),
               arrow = arrow(length = unit(0.35,"cm")),
               color = "black") +
  
  geom_text_repel(data = env_arrows,
                  aes(RDA1, RDA2, label = Variable),
                  fontface = "bold") +
  
  theme_bw() +
  
  labs(
    x = glue("RDA1 ({pe[1]}%)"),
    y = glue("RDA2 ({pe[2]}%)"),
    title = "RDA: Harmala Soil Microbiome ~ Soil Variables"
  )

print(p_rda)

############################################################
## 16️⃣ SAVE
############################################################
ggsave(file.path(res_path, "RDA_Harmala.pdf"),
       p_rda, width = 8, height = 7)

ggsave(file.path(res_path, "RDA_Harmala.jpg"),
       p_rda, width = 8, height = 7, dpi = 300)