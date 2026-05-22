############################################################
## FINAL dbRDA ANALYSIS — Grara
## Bray + PERMANOVA + betadisper + envfit
## Taxonomy Harmonization
## Saves ALL statistics + figure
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
                      "dbRDA_Taxa_Genus")
dir_create(res_path)

############################################################
## 3️⃣ LOAD PHYLOSEQ
############################################################

ps <- readRDS(ps_file)

ps <- subset_samples(ps, Ecosystem == "Grara")
ps <- prune_taxa(taxa_sums(ps) > 0, ps)

ps <- subset_taxa(ps,
                  !(Order == "Chloroplast") &
                    !(Family == "Mitochondria"))

############################################################
## 4️⃣ TAXONOMY HARMONIZATION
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
## 5️⃣ AGGREGATE TO GENUS
############################################################

ps_genus <- tax_glom(ps, taxrank = "Genus")

genus_names <- as.character(tax_table(ps_genus)[,"Genus"])
taxa_names(ps_genus) <- genus_names

stopifnot(sum(duplicated(taxa_names(ps_genus))) == 0)

############################################################
## 6️⃣ SELECT TOP 20 GENERA
############################################################

ps_rel <- transform_sample_counts(ps_genus,
                                  function(x) x / sum(x))

top20 <- names(sort(taxa_sums(ps_rel),
                    decreasing = TRUE))[1:20]

ps_top <- prune_taxa(top20, ps_genus)

otu_mat <- as.data.frame(otu_table(ps_top))
if (taxa_are_rows(ps_top)) otu_mat <- t(otu_mat)

############################################################
## 7️⃣ LOAD SOIL DATA
############################################################

env_data <- read.csv(env_file,
                     sep = "\t",
                     stringsAsFactors = FALSE,
                     check.names = FALSE)

env_data <- env_data %>% filter(Ecosystem == "Grara")
env_data[env_data == "< LQ"] <- NA

env_data <- env_data %>%
  mutate(across(-c(ID, Ecosystem, Site),
                ~ as.numeric(gsub(",", ".", .))))

rownames(env_data) <- trimws(env_data$ID)

meta_df <- as(sample_data(ps_top), "data.frame")
meta_df$Sample <- rownames(meta_df)
meta_df$Exp_ID <- trimws(meta_df$Exp_ID)

common_ids <- intersect(meta_df$Exp_ID, rownames(env_data))

meta_df <- meta_df %>% filter(Exp_ID %in% common_ids)
otu_mat <- otu_mat[meta_df$Sample, ]

soil_df <- env_data[meta_df$Exp_ID, ]
soil_numeric <- soil_df %>% select(where(is.numeric))

colnames(soil_numeric) <- colnames(soil_numeric) %>%
  gsub(" \\(.*?\\)", "", .) %>%
  gsub("%", "", .) %>%
  gsub("[/ -]", "_", .)

soil_scaled <- as.data.frame(scale(soil_numeric))

############################################################
## 8️⃣ dbRDA (Bray)
############################################################

bray_dist <- vegdist(otu_mat, method = "bray")

form_dbRDA <- as.formula(
  glue("bray_dist ~ {paste(colnames(soil_scaled), collapse = ' + ')}")
)

dbRDA_res <- capscale(form_dbRDA,
                      data = soil_scaled)

############################################################
## 9️⃣ STATISTICS
############################################################

# dbRDA overall & marginal tests
anova_overall <- anova(dbRDA_res, permutations = 999)
anova_terms   <- anova(dbRDA_res, by = "margin", permutations = 999)

write.csv(as.data.frame(anova_overall),
          file.path(res_path, "dbRDA_ANOVA_overall.csv"))

write.csv(as.data.frame(anova_terms),
          file.path(res_path, "dbRDA_ANOVA_marginal.csv"))

# Adjusted R²
r2 <- RsquareAdj(dbRDA_res)
write.csv(data.frame(R2 = r2$r.squared,
                     Adjusted_R2 = r2$adj.r.squared),
          file.path(res_path, "dbRDA_R2.csv"),
          row.names = FALSE)

# Eigenvalues
eig_vals <- dbRDA_res$CCA$eig
eig_df <- data.frame(
  Axis = names(eig_vals),
  Eigenvalue = eig_vals,
  Percent = eig_vals / dbRDA_res$tot.chi * 100
)

write.csv(eig_df,
          file.path(res_path, "dbRDA_Eigenvalues.csv"),
          row.names = FALSE)

# VIF
vif_values <- vif.cca(dbRDA_res)
write.csv(data.frame(Variable = names(vif_values),
                     VIF = vif_values),
          file.path(res_path, "dbRDA_VIF.csv"),
          row.names = FALSE)

############################################################
## 🔟 PERMANOVA
############################################################

adonis_res <- adonis2(bray_dist ~ .,
                      data = soil_scaled,
                      permutations = 999)

write.csv(as.data.frame(adonis_res),
          file.path(res_path, "PERMANOVA_results.csv"))

############################################################
## 1️⃣1️⃣ DISPERSION TEST
############################################################

disp <- betadisper(bray_dist, meta_df$Site)
disp_test <- anova(disp)

write.csv(as.data.frame(disp_test),
          file.path(res_path, "BETADISPER_results.csv"))

############################################################
## 1️⃣2️⃣ envfit (Genera)
############################################################

fit_genus <- envfit(dbRDA_res,
                    otu_mat,
                    permutations = 999)

genus_scores <- as.data.frame(scores(fit_genus, display = "vectors"))
colnames(genus_scores)[1:2] <- c("RDA1","RDA2")

genus_scores$Genus <- rownames(genus_scores)
genus_scores$pval  <- fit_genus$vectors$pvals

genus_scores_sig <- genus_scores %>%
  filter(pval < 0.05)

write.csv(genus_scores,
          file.path(res_path, "envfit_Genera_All.csv"),
          row.names = FALSE)

write.csv(genus_scores_sig,
          file.path(res_path, "envfit_Genera_p05.csv"),
          row.names = FALSE)

############################################################
## 1️⃣3️⃣ PLOT
############################################################

env_arrows <- scores(dbRDA_res,
                     display = "bp",
                     scaling = 2) %>%
  as.data.frame() %>%
  rownames_to_column("Variable")

colnames(env_arrows)[2:3] <- c("RDA1","RDA2")

env_arrows$norm <- sqrt(env_arrows$RDA1^2 + env_arrows$RDA2^2)
env_arrows$RDA1_lab <- (env_arrows$RDA1 / env_arrows$norm) * 0.85
env_arrows$RDA2_lab <- (env_arrows$RDA2 / env_arrows$norm) * 0.85

site_scores <- scores(dbRDA_res,
                      display = "sites",
                      scaling = 2) %>%
  as.data.frame() %>%
  rownames_to_column("Sample")

colnames(site_scores)[2:3] <- c("RDA1","RDA2")

site_scores <- left_join(site_scores,
                         meta_df,
                         by = "Sample")

pe <- round(eig_df$Percent[1:2], 1)

p_dbRDA <- ggplot() +
  geom_point(data = site_scores,
             aes(RDA1, RDA2, color = Site),
             size = 4, alpha = 0.9) +
  geom_segment(data = genus_scores_sig,
               aes(x = 0, y = 0,
                   xend = RDA1,
                   yend = RDA2),
               arrow = arrow(length = unit(0.25,"cm")),
               color = "#1f78b4", linewidth = 0.8) +
  geom_segment(data = env_arrows,
               aes(x = 0, y = 0,
                   xend = RDA1,
                   yend = RDA2),
               arrow = arrow(length = unit(0.4,"cm")),
               color = "black", linewidth = 1.8) +
  geom_label_repel(data = env_arrows,
                   aes(x = RDA1_lab,
                       y = RDA2_lab,
                       label = Variable),
                   fontface = "bold",
                   size = 5,
                   fill = "white",
                   label.size = 0.2,
                   segment.color = NA) +
  stat_ellipse(data = site_scores,
               aes(RDA1, RDA2, color = Site),
               level = 0.95) +
  geom_text_repel(data = genus_scores_sig,
                  aes(RDA1, RDA2, label = Genus),
                  size = 4,
                  color = "#D62728",
                  max.overlaps = Inf) +
  theme_bw(base_size = 14) +
  labs(x = glue("dbRDA1 ({pe[1]}%)"),
       y = glue("dbRDA2 ({pe[2]}%)"),
       title = "dbRDA: Significant Genera (p < 0.05)")

print(p_dbRDA)

ggsave(file.path(res_path, "dbRDA_Genus_FINAL.pdf"),
       p_dbRDA, width = 8, height = 7)

ggsave(file.path(res_path, "dbRDA_Genus_FINAL.jpg"),
       p_dbRDA, width = 8, height = 7, dpi = 300)