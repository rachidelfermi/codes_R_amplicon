############################################################
## dbRDA — HARMALA soil microbiome ~ soil variables
############################################################

rm(list = ls())

############################################################
## LIBRARIES
############################################################
suppressPackageStartupMessages({
  library(phyloseq)
  library(vegan)
  library(tidyverse)
  library(glue)
  library(ggrepel)
  library(fs)
})

############################################################
## PATHS
############################################################
base_path <- "/home/bio/Genomics/dada2_github/salma_harmala/dada2"
setwd(base_path)

ps_file  <- "phyloseq_harmala.rds"
env_file <- "PCC_metadata_soil.csv"

res_path <- file.path(base_path,
                      "..",
                      "result_and_plot",
                      "dbRDA_Harmala")
dir_create(res_path)

############################################################
## 1️⃣ LOAD PHYLOSEQ
############################################################
ps <- readRDS(ps_file)

# Clean metadata
meta <- data.frame(sample_data(ps))
meta$Year <- trimws(meta$Year)
meta$Year <- gsub("Fisrt year", "First year", meta$Year)
meta$Compartment <- trimws(meta$Compartment)

sample_data(ps) <- meta

# Keep soil only
ps <- subset_samples(ps, Compartment == "Soil")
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
## 4️⃣ LOAD SOIL DATA
############################################################
env_data <- read.csv(env_file,
                     sep = ",",
                     stringsAsFactors = FALSE,
                     check.names = FALSE)

# Remove columns with NA (same as your working pipeline)
env_data <- env_data[, colSums(is.na(env_data)) == 0]

# Clean column names
colnames(env_data) <- colnames(env_data) %>% trimws() 


# Clean values
env_data[env_data == "< LQ"] <- NA

# Convert numeric columns
env_data <- env_data %>%
  mutate(across(
    -c(ID, Year, Compartement),
    ~ as.numeric(gsub(",", ".", .))
  ))

# Clean IDs
env_data$ID <- trimws(env_data$ID)
rownames(env_data) <- env_data$ID

run_dbRDA <- function(ps_obj, env_data, label){
  
  message("Running dbRDA for: ", label)
  
  ############################################################
  ## RELATIVE ABUNDANCE
  ############################################################
  ps_rela <- transform_sample_counts(ps_obj, function(x) x / sum(x))
  
  ############################################################
  ## BRAY DISTANCE
  ############################################################
  bray_dist <- phyloseq::distance(ps_rela, method = "bray")
  
  ############################################################
  ## MATCH SAMPLES
  ############################################################
  meta_df <- data.frame(sample_data(ps_rela))
  meta_df$Sample <- rownames(meta_df)
  meta_df$ID <- trimws(meta_df$Sample)
  
  common_ids <- intersect(meta_df$ID, rownames(env_data))
  
  meta_df <- meta_df[meta_df$ID %in% common_ids, ]
  
  bray_dist <- as.dist(as.matrix(bray_dist)[
    meta_df$Sample,
    meta_df$Sample
  ])
  
  soil_df <- env_data[common_ids, ]
  soil_df <- soil_df[match(meta_df$ID, rownames(soil_df)), ]
  
  ############################################################
  ## STANDARDIZE VARIABLES
  ############################################################
  soil_numeric <- soil_df %>%
    dplyr::select(where(is.numeric))
  
  # Clean column names for safe formula usage
  colnames(soil_numeric) <- colnames(soil_numeric) %>%
    trimws() %>%
    make.names()
  
  soil_scaled <- as.data.frame(scale(soil_numeric))
  
  ############################################################
  ## dbRDA
  ############################################################
  form_dbRDA <- as.formula(
    paste("bray_dist ~", paste(colnames(soil_scaled), collapse = " + "))
  )
  
  dbRDA_res <- capscale(
    form_dbRDA,
    data = soil_scaled,
    add = TRUE,
    na.action = na.omit
  )
  
  ############################################################
  ## STATS
  ############################################################
  write.csv(as.data.frame(anova(dbRDA_res, permutations = 999)),
            file.path(res_path, paste0("dbRDA_", label, "_ANOVA_overall.csv")))
  
  write.csv(as.data.frame(anova(dbRDA_res, by = "margin", permutations = 999)),
            file.path(res_path, paste0("dbRDA_", label, "_ANOVA_terms.csv")))
  
  ############################################################
  ## VARIANCE
  ############################################################
  eig_vals <- dbRDA_res$CA$eig
  percent_explained <- eig_vals / sum(eig_vals) * 100
  pe <- round(percent_explained[1:2], 1)
  
  ############################################################
  ## SCORES
  ############################################################
  sites <- scores(dbRDA_res, display = "sites") %>%
    as.data.frame() %>%
    rownames_to_column("Sample")
  
  colnames(sites)[2:3] <- c("dbRDA1", "dbRDA2")
  
  plot_df <- left_join(sites, meta_df, by = "Sample")
  
  env_arrows <- scores(dbRDA_res, display = "bp") %>%
    as.data.frame() %>%
    rownames_to_column("Variable")
  
  colnames(env_arrows)[2:3] <- c("dbRDA1", "dbRDA2")
  
  ############################################################
  ## PLOT
  ############################################################
  p <- ggplot(plot_df, aes(dbRDA1, dbRDA2)) +
    
    geom_point(aes(color = Year), size = 3) +
    
    stat_ellipse(aes(color = Year), linewidth = 1) +
    
    geom_segment(
      data = env_arrows,
      aes(x = 0, y = 0, xend = dbRDA1, yend = dbRDA2),
      arrow = arrow(length = unit(0.3, "cm")),
      color = "black"
    ) +
    
    geom_text_repel(
      data = env_arrows,
      aes(dbRDA1, dbRDA2, label = Variable),
      fontface = "bold",
      size = 4
    ) +
    
    theme_bw(base_size = 13) +
    
    labs(
      x = glue("dbRDA1 ({pe[1]}%)"),
      y = glue("dbRDA2 ({pe[2]}%)"),
      title = paste("dbRDA —", label)
    )
  
  print(p)
  
  ggsave(file.path(res_path, paste0("dbRDA_", label, ".pdf")),
         p, width = 8, height = 7)
  
  ggsave(file.path(res_path, paste0("dbRDA_", label, ".jpg")),
         p, width = 8, height = 7, dpi = 300)
}

run_dbRDA(ps, env_data, "GLOBAL")
ps_first <- subset_samples(ps, Year == "First year")
ps_first <- prune_taxa(taxa_sums(ps_first) > 0, ps_first)

run_dbRDA(ps_first, env_data, "First_year")

ps_second <- subset_samples(ps, Year == "Second year")
ps_second <- prune_taxa(taxa_sums(ps_second) > 0, ps_second)

run_dbRDA(ps_second, env_data, "Second_year")

