############################################################
## dbRDA — Grara 16S microbiome ~ soil variables
## Colored by Site
############################################################

rm(list = ls())

############################################################
## LIBRARIES
############################################################

library(phyloseq)
library(vegan)
library(tidyverse)
library(glue)
library(ggrepel)
library(fs)

############################################################
## PATHS
############################################################

base_path <- "/home/bio/Genomics/dada2_github/bulbul/samuel"
setwd(base_path)

ps_file  <- "phyloseq_genus_res_merged_SiteRenamed.rds"
env_file <- "Soil_Physico_Chemical.csv"

res_path <- file.path(base_path, "result_and_plot", "dbRDA_Grara_soil")
dir_create(res_path)

############################################################
## 1️⃣ LOAD PHYLOSEQ & SUBSET GRARA
############################################################

ps <- readRDS(ps_file)

ps <- subset_samples(ps, Ecosystem == "Grara")
ps <- prune_taxa(taxa_sums(ps) > 0, ps)

############################################################
## 2️⃣ RELATIVE ABUNDANCE
############################################################

ps_rela <- transform_sample_counts(ps, function(x) x / sum(x))

############################################################
## 3️⃣ BRAY–CURTIS DISTANCE
############################################################

bray_dist <- phyloseq::distance(ps_rela, method = "bray")

############################################################
## 4️⃣ LOAD & PREPARE SOIL DATA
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

rownames(env_data) <- env_data$ID

############################################################
## 5️⃣ MATCH SOIL ↔ PHYLOSEQ (ID ↔ Exp_ID)
############################################################

meta_df <- as(sample_data(ps_rela), "data.frame")
meta_df$Sample <- rownames(meta_df)

meta_df <- meta_df %>%
  mutate(Exp_ID = trimws(Exp_ID))

rownames(env_data) <- trimws(rownames(env_data))

common_ids <- intersect(meta_df$Exp_ID, rownames(env_data))

meta_df <- meta_df %>%
  filter(Exp_ID %in% common_ids)

bray_dist <- as.dist(as.matrix(bray_dist)[
  meta_df$Sample,
  meta_df$Sample
])

soil_df <- env_data[common_ids, ]

soil_df <- soil_df[
  match(meta_df$Exp_ID, rownames(soil_df)),
]

############################################################
## 6️⃣ STANDARDIZE SOIL VARIABLES
############################################################

soil_numeric <- soil_df %>%
  select(where(is.numeric))
############################################################
# CLEAN SOIL VARIABLE NAMES (VERY IMPORTANT)
############################################################

colnames(soil_numeric) <- colnames(soil_numeric) %>%
  gsub(" \\(.*?\\)", "", .) %>%   # remove parentheses content
  gsub("%", "", .) %>%           
  gsub("/", "_", .) %>%          
  gsub("-", "_", .) %>%          
  gsub(" ", "_", .)

# Re-scale after renaming
soil_scaled <- scale(soil_numeric)
soil_scaled <- as.data.frame(soil_scaled)


############################################################
## 7️⃣ dbRDA
############################################################

form_dbRDA <- as.formula(
  glue("bray_dist ~ {paste(colnames(soil_scaled), collapse = ' + ')}")
)

dbRDA_res <- capscale(
  form_dbRDA,
  data = as.data.frame(soil_scaled),
  add = TRUE,
  na.action = na.omit
)

############################################################
## 8️⃣ MODEL TESTS
############################################################

anova_overall <- anova(dbRDA_res, permutations = 999)
anova_terms   <- anova(dbRDA_res, by = "margin", permutations = 999)
vifs          <- vif.cca(dbRDA_res)

write.csv(as.data.frame(anova_overall),
          file = file.path(res_path, "dbRDA_ANOVA_overall.csv"))

write.csv(as.data.frame(anova_terms),
          file = file.path(res_path, "dbRDA_ANOVA_marginal.csv"))

write.csv(
  data.frame(Variable = names(vifs), VIF = vifs),
  file = file.path(res_path, "dbRDA_VIF.csv"),
  row.names = FALSE
)

############################################################
## 9️⃣ EXPLAINED VARIANCE
############################################################


# Use unconstrained eigenvalues (MDS axes)
eig_vals <- dbRDA_res$CA$eig

percent_explained <- eig_vals / sum(eig_vals) * 100
pe <- round(percent_explained[1:2], 1)
############################################################
## 10️⃣ SITE SCORES
############################################################

sites <- scores(dbRDA_res, display = "sites") %>%
  as.data.frame() %>%
  rownames_to_column("Sample")

colnames(sites)[2:3] <- c("dbRDA1", "dbRDA2")

plot_df <- sites %>%
  left_join(meta_df, by = c("Sample"))

plot_df$Site <- factor(plot_df$Site)

############################################################
## 11️⃣ ENVIRONMENTAL ARROWS
############################################################

env_arrows <- scores(dbRDA_res, display = "bp") %>%
  as.data.frame() %>%
  rownames_to_column("Variable")

colnames(env_arrows)[2:3] <- c("dbRDA1", "dbRDA2")

############################################################
## 12️⃣ PLOT
############################################################

p_dbRDA <- ggplot(plot_df, aes(dbRDA1, dbRDA2)) +
  
  geom_point(
    aes(color = Site),
    size = 3,
    alpha = 0.9
  ) +
  
  scale_color_manual(
    values = c("Site1" = "#1f78b4", "Site2" = "#e31a1c"),
    name = "Site"
  ) +
  
  geom_segment(
    data = env_arrows,
    aes(
      x = 0, y = 0,
      xend = dbRDA1, yend = dbRDA2
    ),
    arrow = arrow(length = unit(0.3, "cm")),
    linewidth = 0.8,
    color = "black"
  ) +
  
  geom_text_repel(
    data = env_arrows,
    aes(dbRDA1, dbRDA2, label = Variable),
    size = 4,
    fontface = "bold"
  ) +
  
  theme_bw(base_size = 13) +
  
  theme(
    axis.text = element_text(face = "bold"),
    axis.title = element_text(face = "bold"),
    legend.title = element_text(face = "bold")
  ) +
  
  labs(
    x = glue("dbRDA1 ({pe[1]}%)"),
    y = glue("dbRDA2 ({pe[2]}%)"),
    title = "dbRDA"
    
  )

print(p_dbRDA)

# Save as PDF (vector, best for publication)
ggsave(
  filename = file.path(res_path, "dbRDA_Grara_Soil.pdf"),
  plot = p_dbRDA,
  width = 8,
  height = 7
)

# Save as JPG (high-resolution)
ggsave(
  filename = file.path(res_path, "dbRDA_Grara_Soil.jpg"),
  plot = p_dbRDA,
  width = 8,
  height = 7,
  dpi = 300
)
