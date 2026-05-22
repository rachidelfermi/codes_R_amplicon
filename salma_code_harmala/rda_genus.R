############################################################
## RDA — HARMALA (GLOBAL + PER YEAR)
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
env_file <- "PCC_metadata_soil.csv"

res_path <- file.path(base_path, "..", "result_and_plot", "RDA_Harmala")
dir_create(res_path)

############################################################
## 3️⃣ LOAD & CLEAN PHYLOSEQ
############################################################
ps <- readRDS(ps_file)

meta <- data.frame(sample_data(ps))
meta$Year <- trimws(meta$Year)
meta$Year <- gsub("Fisrt year", "First year", meta$Year)
meta$Compartment <- trimws(meta$Compartment)

sample_data(ps) <- meta

ps <- subset_samples(ps, Compartment == "Soil")
ps <- prune_taxa(taxa_sums(ps) > 0, ps)

############################################################
## 4️⃣ REMOVE NON-BACTERIAL
############################################################
ps <- subset_taxa(ps,
                  !(Order == "Chloroplast") &
                    !(Family == "Mitochondria"))

############################################################
## 5️⃣ GENUS LEVEL + TOP20
############################################################
ps_genus <- tax_glom(ps, taxrank = "Genus")

tax_df <- as.data.frame(tax_table(ps_genus))
tax_df$Genus[is.na(tax_df$Genus) | tax_df$Genus == ""] <- "Unclassified"
taxa_names(ps_genus) <- make.unique(tax_df$Genus)

ps_rel <- transform_sample_counts(ps_genus, function(x) x / sum(x))
top20 <- names(sort(taxa_sums(ps_rel), decreasing = TRUE))[1:20]
ps_top <- prune_taxa(top20, ps_genus)

############################################################
## 6️⃣ OTU MATRIX + HELLINGER
############################################################
otu_mat <- as.data.frame(otu_table(ps_top))
if (taxa_are_rows(ps_top)) otu_mat <- t(otu_mat)

otu_hell <- decostand(otu_mat, method = "hellinger")

############################################################
## 7️⃣ LOAD ENV DATA
############################################################
env_data <- read.csv(env_file, sep = ",",
                     stringsAsFactors = FALSE,
                     check.names = FALSE)

env_data <- env_data[, colSums(is.na(env_data)) == 0]

colnames(env_data) <- colnames(env_data) %>%
  trimws() %>%
  gsub("\\(.*?\\)", "", .) %>%
  gsub("%", "", .) %>%
  gsub("\\s+", "_", .) %>%
  make.names()

env_data[env_data == "< LQ"] <- NA

env_data <- env_data %>%
  mutate(across(-c(ID, Year, Compartement),
                ~ as.numeric(gsub(",", ".", .))))

env_data$ID <- trimws(env_data$ID)
rownames(env_data) <- env_data$ID

############################################################
## 🔥 CORE FUNCTION
############################################################
run_RDA <- function(ps_obj, otu_hell, env_data, label){
  
  message("Running RDA: ", label)
  
  meta_df <- data.frame(sample_data(ps_obj))
  meta_df$Sample <- rownames(meta_df)
  meta_df$ID <- trimws(meta_df$Sample)
  
  common_ids <- intersect(meta_df$ID, rownames(env_data))
  
  meta_df <- meta_df[meta_df$ID %in% common_ids, ]
  otu_sub <- otu_hell[meta_df$Sample, ]
  
  soil_df <- env_data[common_ids, ]
  soil_df <- soil_df[match(meta_df$ID, rownames(soil_df)), ]
  
  ##########################################################
  ## SCALE ENV
  ##########################################################
  soil_numeric <- soil_df %>% select(where(is.numeric))
  soil_scaled <- as.data.frame(scale(soil_numeric))
  
  ##########################################################
  ## RDA
  ##########################################################
  form <- as.formula(
    paste("otu_sub ~", paste(colnames(soil_scaled), collapse = " + "))
  )
  
  rda_res <- rda(form, data = soil_scaled, na.action = na.omit)
  
  ##########################################################
  ## SAVE STATS
  ##########################################################
  write.csv(as.data.frame(anova(rda_res, permutations = 999)),
            file.path(res_path, paste0(label, "_ANOVA_overall.csv")))
  
  write.csv(as.data.frame(anova(rda_res, by = "margin", permutations = 999)),
            file.path(res_path, paste0(label, "_ANOVA_terms.csv")))
  
  ##########################################################
  ## VARIANCE
  ##########################################################
  eig_vals <- rda_res$CCA$eig
  pe <- round((eig_vals / rda_res$tot.chi * 100)[1:2], 1)
  
  ##########################################################
  ## SCORES
  ##########################################################
  sites <- scores(rda_res, display = "sites", scaling = 2) %>%
    as.data.frame() %>%
    rownames_to_column("Sample")
  
  colnames(sites)[2:3] <- c("RDA1","RDA2")
  sites <- left_join(sites, meta_df, by = "Sample")
  
  genus <- scores(rda_res, display = "species", scaling = 2) %>%
    as.data.frame() %>%
    rownames_to_column("Genus")
  
  colnames(genus)[2:3] <- c("RDA1","RDA2")
  
  env <- scores(rda_res, display = "bp", scaling = 2) %>%
    as.data.frame() %>%
    rownames_to_column("Variable")
  
  colnames(env)[2:3] <- c("RDA1","RDA2")
  
  ##########################################################
  ## PLOT
  ##########################################################
  ##########################################################
  ## PLOT (UPDATED STYLE)
  ##########################################################
  p <- ggplot() +
    
    geom_point(data = sites,
               aes(RDA1, RDA2, color = Year),
               size = 4) +
    
    stat_ellipse(data = sites,
                 aes(RDA1, RDA2, color = Year),
                 linewidth = 1) +
    
    # 🔵 ENV VARIABLES (BLUE)
    geom_segment(data = env,
                 aes(x = 0, y = 0,
                     xend = RDA1, yend = RDA2),
                 arrow = arrow(length = unit(0.35,"cm")),
                 color = "#1f78b4") +
    
    geom_text_repel(data = env,
                    aes(RDA1, RDA2, label = Variable),
                    fontface = "bold",
                    color = "#1f78b4",
                    size = 4) +
    
    # ⚫ GENERA (BLACK + BOLD)
    geom_segment(data = genus,
                 aes(x = 0, y = 0,
                     xend = RDA1, yend = RDA2),
                 arrow = arrow(length = unit(0.25,"cm")),
                 color = "black") +
    
    geom_text_repel(data = genus,
                    aes(RDA1, RDA2, label = Genus),
                    size = 3.5,
                    color = "black",
                    fontface = "bold") +
    
    theme_bw(base_size = 14) +
    
    labs(
      x = glue("RDA1 ({pe[1]}%)"),
      y = glue("RDA2 ({pe[2]}%)"),
      title = paste("RDA —", label)
    )
  
  ggsave(file.path(res_path, paste0(label, ".pdf")), p, width=8, height=7)
  ggsave(file.path(res_path, paste0(label, ".jpg")), p, width=8, height=7, dpi=300)
  
  return(p)
}

############################################################
## 🚀 RUN ANALYSES
############################################################

# GLOBAL
run_RDA(ps_top, otu_hell, env_data, "GLOBAL")

# PER YEAR
years <- unique(sample_data(ps_top)$Year)

for (yr in years){
  
  ps_sub <- subset_samples(ps_top, Year == yr)
  samples_keep <- sample_names(ps_sub)
  
  run_RDA(
    ps_sub,
    otu_hell[samples_keep, ],
    env_data,
    paste0("RDA_", gsub(" ", "_", yr))
  )
}
