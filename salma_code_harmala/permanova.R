############################################################
## PERMANOVA — HARMALA (FINAL CLEAN PIPELINE)
############################################################

rm(list = ls())

############################################################
## 1️⃣ LIBRARIES
############################################################
suppressPackageStartupMessages({
  library(phyloseq)
  library(vegan)
  library(tidyverse)
  library(fs)
})

############################################################
## 2️⃣ PATHS
############################################################
base_path <- "/home/bio/Genomics/dada2_github/salma_harmala/dada2"
setwd(base_path)

ps <- readRDS("phyloseq_harmala.rds")

res_path <- file.path(base_path,
                      "..",
                      "result_and_plot",
                      "PERMANOVA_Harmala")
dir_create(res_path)

############################################################
## 3️⃣ REMOVE SEEDS + CLEAN METADATA
############################################################
meta <- data.frame(sample_data(ps))

meta$Year <- trimws(meta$Year)
meta$Compartment <- trimws(meta$Compartment)

# ❌ Remove Seeds
keep_samples <- rownames(meta)[meta$Compartment != "Seeds"]
ps <- prune_samples(keep_samples, ps)

############################################################
## 4️⃣ FILTERING (ROBUST ORDER)
############################################################

# Remove empty samples first
ps <- prune_samples(sample_sums(ps) > 0, ps)

# Remove rare taxa
ps <- prune_taxa(taxa_sums(ps) > 1, ps)

# Remove low-depth samples (adjust threshold if needed)
ps <- prune_samples(sample_sums(ps) > 1000, ps)

############################################################
## 5️⃣ SYNC METADATA (CRITICAL)
############################################################
meta <- data.frame(sample_data(ps))

meta$Year <- factor(trimws(meta$Year))
meta$Compartment <- factor(trimws(meta$Compartment))

meta$Sample <- rownames(meta)

############################################################
## 6️⃣ DISTANCE MATRIX (NO RELATIVE ABUNDANCE)
############################################################
bray <- phyloseq::distance(ps, method = "bray")

# Safety check
stopifnot(all(meta$Sample %in% rownames(as.matrix(bray))))

############################################################
## 7️⃣ GLOBAL PERMANOVA
############################################################
global_res <- adonis2(
  bray ~ Year + Compartment + Year:Compartment,
  data = meta,
  permutations = 999
)

write.csv(as.data.frame(global_res),
          file.path(res_path, "PERMANOVA_GLOBAL.csv"))

############################################################
## 8️⃣ WITHIN YEAR (BETWEEN COMPARTMENTS)
############################################################
years <- unique(meta$Year)

for (yr in years){
  
  sub_meta <- meta %>% filter(Year == yr)
  
  if(length(unique(sub_meta$Compartment)) < 2 || nrow(sub_meta) < 5){
    message("Skipping year: ", yr)
    next
  }
  
  samples <- sub_meta$Sample
  sub_dist <- as.dist(as.matrix(bray)[samples, samples])
  
  res <- adonis2(sub_dist ~ Compartment,
                 data = sub_meta,
                 permutations = 999)
  
  write.csv(as.data.frame(res),
            file.path(res_path,
                      paste0("PERMANOVA_", gsub(" ", "_", yr), "_Compartment.csv")))
}

############################################################
## 9️⃣ SAME COMPARTMENT ACROSS YEARS
############################################################
compartments <- unique(meta$Compartment)

for (comp in compartments){
  
  sub_meta <- meta %>% filter(Compartment == comp)
  
  if(length(unique(sub_meta$Year)) < 2 || nrow(sub_meta) < 5){
    message("Skipping compartment: ", comp)
    next
  }
  
  samples <- sub_meta$Sample
  sub_dist <- as.dist(as.matrix(bray)[samples, samples])
  
  res <- adonis2(sub_dist ~ Year,
                 data = sub_meta,
                 permutations = 999)
  
  write.csv(as.data.frame(res),
            file.path(res_path,
                      paste0("PERMANOVA_", comp, "_Year.csv")))
}

############################################################
## 🔟 DISPERSION TEST (MANDATORY)
############################################################

# Year dispersion
disp_year <- betadisper(bray, meta$Year)
disp_year_test <- anova(disp_year)
write.csv(as.data.frame(disp_year_test),
          file.path(res_path, "Dispersion_Year.csv"))

# Compartment dispersion
disp_comp <- betadisper(bray, meta$Compartment)
disp_comp_test <- anova(disp_comp)
write.csv(as.data.frame(disp_comp_test),
          file.path(res_path, "Dispersion_Compartment.csv"))

############################################################
## DONE
############################################################
message("PERMANOVA analysis completed ✔")