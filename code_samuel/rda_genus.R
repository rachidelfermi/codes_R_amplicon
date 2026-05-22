############################################################
## PUBLICATION-STYLE RDA
## Major Genera ~ Soil Variables (Grara)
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

base_path <- "/home/bio/Genomics/dada2_github/bulbul/samuel"
setwd(base_path)

ps_file  <- "phyloseq_genus_res_merged_SiteRenamed.rds"
env_file <- "Soil_Physico_Chemical.csv"

res_path <- file.path(base_path,
                      "result_and_plot",
                      "RDA_Taxa_Genus_Publication")
dir_create(res_path)

############################################################
## 3️⃣ LOAD PHYLOSEQ
############################################################

ps <- readRDS(ps_file)

# Subset ecosystem
ps <- subset_samples(ps, Ecosystem == "Grara")
ps <- prune_taxa(taxa_sums(ps) > 0, ps)

############################################################
## 4️⃣ REMOVE NON-BACTERIAL SIGNAL (SAFETY)
############################################################

ps <- subset_taxa(ps,
                  !(Order == "Chloroplast") &
                    !(Family == "Mitochondria"))

############################################################
## 5️⃣ AGGREGATE TO GENUS
############################################################

ps_genus <- tax_glom(ps, taxrank = "Genus")

tax_df <- as.data.frame(tax_table(ps_genus))
tax_df$Genus[is.na(tax_df$Genus)] <- "Unclassified"
tax_df$Genus[tax_df$Genus == ""] <- "Unclassified"

taxa_names(ps_genus) <- make.unique(tax_df$Genus)

############################################################
## 6️⃣ SELECT TOP 20 MAJOR GENERA
############################################################

ps_rel <- transform_sample_counts(ps_genus,
                                  function(x) x / sum(x))

top20 <- names(sort(taxa_sums(ps_rel),
                    decreasing = TRUE))[1:20]

ps_top <- prune_taxa(top20, ps_genus)

otu_mat <- as.data.frame(otu_table(ps_top))

if (taxa_are_rows(ps_top)) {
  otu_mat <- t(otu_mat)
}

############################################################
## 7️⃣ HELLINGER TRANSFORMATION
############################################################

otu_hell <- decostand(otu_mat, method = "hellinger")

############################################################
## 8️⃣ LOAD SOIL DATA
############################################################

env_data <- read.csv(env_file,
                     sep = "\t",
                     stringsAsFactors = FALSE,
                     check.names = FALSE)

env_data <- env_data %>%
  filter(Ecosystem == "Grara")

env_data[env_data == "< LQ"] <- NA

env_data <- env_data %>%
  mutate(across(
    -c(ID, Ecosystem, Site),
    ~ as.numeric(gsub(",", ".", .))
  ))

rownames(env_data) <- trimws(env_data$ID)

############################################################
## 9️⃣ MATCH SAMPLES
############################################################

meta_df <- data.frame(sample_data(ps_top),
                      check.names = FALSE)

meta_df$Sample <- rownames(meta_df)
meta_df$Exp_ID <- trimws(as.character(meta_df$Exp_ID))

common_ids <- intersect(meta_df$Exp_ID,
                        rownames(env_data))

meta_df <- meta_df[meta_df$Exp_ID %in% common_ids, ]

otu_hell <- otu_hell[meta_df$Sample, ]

soil_df <- env_data[common_ids, ]
soil_df <- soil_df[match(meta_df$Exp_ID,
                         rownames(soil_df)), ]

############################################################
## 🔟 STANDARDIZE SOIL VARIABLES
############################################################

soil_numeric <- soil_df %>%
  select(where(is.numeric))

colnames(soil_numeric) <- colnames(soil_numeric) %>%
  gsub(" \\(.*?\\)", "", .) %>%
  gsub("%", "", .) %>%
  gsub("/", "_", .) %>%
  gsub("-", "_", .) %>%
  gsub(" ", "_", .)

soil_scaled <- as.data.frame(scale(soil_numeric))

############################################################
## 11️⃣ RUN RDA
############################################################

form_rda <- as.formula(
  glue("otu_hell ~ {paste(colnames(soil_scaled), collapse = ' + ')}")
)

rda_res <- rda(form_rda,
               data = soil_scaled,
               na.action = na.omit)

############################################################
## 12️⃣ SIGNIFICANCE TESTS
############################################################

anova_overall <- anova(rda_res, permutations = 999)
anova_terms   <- anova(rda_res, by = "margin", permutations = 999)

write.csv(as.data.frame(anova_overall),
          file.path(res_path, "RDA_ANOVA_overall.csv"))

write.csv(as.data.frame(anova_terms),
          file.path(res_path, "RDA_ANOVA_marginal.csv"))

############################################################
## 13️⃣ EXPLAINED VARIANCE (CORRECT)
############################################################

eig_vals <- rda_res$CCA$eig
percent_explained <- eig_vals / rda_res$tot.chi * 100
pe <- round(percent_explained[1:2], 1)

############################################################
## 14️⃣ EXTRACT SCORES
############################################################

# Samples
site_scores <- scores(rda_res,
                      display = "sites",
                      scaling = 2) %>%
  as.data.frame() %>%
  rownames_to_column("Sample")

colnames(site_scores)[2:3] <- c("RDA1","RDA2")

site_scores <- left_join(site_scores,
                         meta_df,
                         by = c("Sample" = "Sample"))

# Genera (as arrows)
genus_scores <- scores(rda_res,
                       display = "species",
                       scaling = 2) %>%
  as.data.frame() %>%
  rownames_to_column("Genus")

colnames(genus_scores)[2:3] <- c("RDA1","RDA2")

# Soil variables
env_arrows <- scores(rda_res,
                     display = "bp",
                     scaling = 2) %>%
  as.data.frame() %>%
  rownames_to_column("Variable")

colnames(env_arrows)[2:3] <- c("RDA1","RDA2")

############################################################
## 15️⃣ PUBLICATION-STYLE PLOT
############################################################

p_rda <- ggplot() +
  
  # Sample points
  geom_point(data = site_scores,
             aes(RDA1, RDA2, color = Site),
             size = 4,
             alpha = 0.9) +
  
  # Genus arrows
  geom_segment(data = genus_scores,
               aes(x = 0, y = 0,
                   xend = RDA1,
                   yend = RDA2),
               arrow = arrow(length = unit(0.25,"cm")),
               color = "#1f78b4",
               linewidth = 0.8) +
  
  geom_text_repel(data = genus_scores,
                  aes(RDA1, RDA2,
                      label = Genus),
                  size = 4,
                  color = "#1f78b4") +
  
  # Soil arrows
  geom_segment(data = env_arrows,
               aes(x = 0, y = 0,
                   xend = RDA1,
                   yend = RDA2),
               arrow = arrow(length = unit(0.35,"cm")),
               color = "black",
               linewidth = 1) +
  
  geom_text_repel(data = env_arrows,
                  aes(RDA1, RDA2,
                      label = Variable),
                  fontface = "bold",
                  size = 4) +
  
  stat_ellipse(data = site_scores,
               aes(RDA1, RDA2, color = Site),
               level = 0.95,
               linewidth = 1) +
  
  theme_bw(base_size = 14) +
  
  labs(
    x = glue("RDA1 ({pe[1]}%)"),
    y = glue("RDA2 ({pe[2]}%)"),
    title = "RDA: Major Genera ~ Soil Physicochemical Variables (Grara)"
  )

print(p_rda)

############################################################
## 16️⃣ SAVE
############################################################

ggsave(file.path(res_path, "RDA_Genus_Publication.pdf"),
       p_rda, width = 8, height = 7)

ggsave(file.path(res_path, "RDA_Genus_Publication.jpg"),
       p_rda, width = 8, height = 7, dpi = 300)