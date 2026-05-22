#!/usr/bin/env Rscript
############################################################
# LIBRARIES
############################################################
library(tidyverse)
library(magrittr)
library(fs)
library(phyloseq)
library(vegan)
library(ggClusterNet)
library(RColorBrewer)
library(multcompView)

############################################################
# PATH
############################################################
path <- "/home/bio/Genomics/dada2_github/bulbul/samuel"
setwd(path)

ps <- readRDS("phyloseq_genus_res_merged_SiteRenamed.rds")

result_path <- file.path(path,"result_and_plot","Base_diversity","alpha_Grara_Site")

plant_path  <- file.path(result_path,"Plant_type")
sample_path <- file.path(result_path,"Sample_type")
global_path <- file.path(result_path,"Global_Site")
dir.create(global_path, recursive = TRUE, showWarnings = FALSE)

dir.create(plant_path,  recursive = TRUE, showWarnings = FALSE)
dir.create(sample_path, recursive = TRUE, showWarnings = FALSE)

############################################################
# SUBSET GRARA
############################################################
ps <- subset_samples(ps, Ecosystem == "Grara")
ps <- prune_samples(sample_sums(ps) > 1000, ps)

cat("Samples after Grara subset:", nsamples(ps), "\n")

############################################################
# FACTORS
############################################################
sample_data(ps)$Site        <- as.factor(sample_data(ps)$Site)
sample_data(ps)$Plant_type  <- as.factor(sample_data(ps)$Plant_type)
sample_data(ps)$Sample_type <- as.factor(sample_data(ps)$Sample_type)

############################################################
# RAREFACTION
############################################################
samplesize <- min(sample_sums(ps))
cat("Rarefaction depth:", samplesize, "\n")

ps11 <- phyloseq::rarefy_even_depth(ps,
                                    sample.size = samplesize,
                                    rngseed = 1,
                                    verbose = FALSE)

ps11 <- phyloseq::filter_taxa(ps11, function(x) sum(x)>0 , TRUE)

############################################################
# ALPHA CALCULATION
############################################################
mapping <- phyloseq::sample_data(ps11)

count <- as.data.frame(t(ggClusterNet::vegan_otu(ps11)))
x <- t(count)

Shannon      <- vegan::diversity(x)
Simpson      <- vegan::diversity(x, index="simpson")
Inv_Simpson  <- vegan::diversity(x, index="invsimpson")

S <- vegan::specnumber(x)

Pielou_evenness  <- Shannon/log(S)
Simpson_evenness <- Inv_Simpson/S

est <- vegan::estimateR(x)
Richness <- est[1,]
Chao1    <- est[2,]
ACE      <- est[4,]

report <- cbind(Shannon, Simpson, Inv_Simpson,
                Pielou_evenness, Simpson_evenness,
                Richness, Chao1, ACE)

alp <- merge(mapping, report, by="row.names", all=FALSE)

write.csv(alp,
          file.path(result_path,"alpha_table_Grara.csv"),
          row.names=FALSE)
############################################################
# GLOBAL Site1 vs Site2 COMPARISON
############################################################


global_stats_list <- list()

for (m in metrics) {
  
  test <- wilcox.test(as.formula(paste(m, "~ Site")),
                      data = alp,
                      exact = FALSE)
  
  global_stats_list[[m]] <- data.frame(
    Metric = m,
    raw_p  = test$p.value
  )
  
  ##########################################################
  # LETTERS
  ##########################################################
  
  sites <- levels(alp$Site)
  pval  <- test$p.value
  
  if (pval < 0.05) {
    letters_df <- data.frame(
      Site = sites,
      Letters = c("a","b")
    )
  } else {
    letters_df <- data.frame(
      Site = sites,
      Letters = c("a","a")
    )
  }
  
  max_y <- max(alp[[m]], na.rm = TRUE)
  
  p <- ggplot(alp,
              aes(x = Site,
                  y = .data[[m]],
                  fill = Site)) +
    geom_boxplot(width = 0.6,
                 outlier.shape = NA) +
    geom_jitter(width = 0.15,
                alpha = 0.6) +
    geom_text(data = letters_df,
              aes(x = Site,
                  y = max_y * 1.05,
                  label = Letters),
              inherit.aes = FALSE,
              size = 6,
              fontface = "bold") +
    theme_bw() +
    ggtitle(paste("Grara —", m, "(Global Site Effect)"))
  
  ggsave(file.path(global_path,
                   paste0("Global_", m, ".png")),
         p, width = 7, height = 6, dpi = 300)
}

############################################################
# SAVE GLOBAL STATS
############################################################

global_stats <- bind_rows(global_stats_list)

global_stats$BH_p <- p.adjust(global_stats$raw_p, method = "BH")
global_stats$Significant <- ifelse(global_stats$BH_p < 0.05,
                                   "Yes","No")

write.csv(global_stats,
          file.path(global_path,
                    "Global_Site1_vs_Site2_statistics.csv"),
          row.names = FALSE)
############################################################
# COLORS
############################################################
plant_cols  <- brewer.pal(length(unique(alp$Plant_type)), "Dark2")
sample_cols <- brewer.pal(length(unique(alp$Sample_type)), "Dark2")
############################################################
# METRICS
############################################################
metrics <- c("Shannon","ACE","Richness","Simpson","Pielou_evenness")

############################################################
# FUNCTION: T1 vs T2 WITHIN GROUP
############################################################
run_site_comparison <- function(data, group_var, colors, save_path, prefix){
  
  all_stats <- list()
  
  for (m in metrics) {
    
    stats_list <- list()
    letters_df <- data.frame()
    
    groups <- unique(data[[group_var]])
    
    for (g in groups) {
      
      df_sub <- data[data[[group_var]] == g, ]
      
      if (length(unique(df_sub$Site)) < 2) next
      
      test <- wilcox.test(as.formula(paste(m, "~ Site")), data = df_sub)
      
      stats_list[[g]] <- data.frame(
        Metric = m,
        Group = g,
        raw_p = test$p.value
      )
    }
    
    metric_df <- bind_rows(stats_list)
    
    if (nrow(metric_df) == 0) next
    
    metric_df$BH_p <- p.adjust(metric_df$raw_p, method="BH")
    metric_df$Significant <- ifelse(metric_df$BH_p < 0.05, "Yes","No")
    
    all_stats[[m]] <- metric_df
    
    ########################################################
    # LETTER GENERATION
    ########################################################
    for (i in 1:nrow(metric_df)) {
      
      g <- metric_df$Group[i]
      pval <- metric_df$BH_p[i]
      
      if (pval < 0.05) {
        tmp <- data.frame(
          Site = unique(sample_data(ps)$Site ),
          Group = g,
          Letters = c("a","b")
        )
      } else {
        tmp <- data.frame(
          Site = unique(sample_data(ps)$Site ),
          Group = g,
          Letters = c("a","a")
        )
      }
      
      letters_df <- rbind(letters_df, tmp)
    }
    
    ########################################################
    # PLOT
    ########################################################
    max_y <- max(data[[m]], na.rm=TRUE)
    
    dodge_val <- 0.8
    
    p <- ggplot(data,
                aes(x = Site,
                    y = .data[[m]],
                    fill = .data[[group_var]])) +
      geom_boxplot(position = position_dodge(dodge_val),
                   width = 0.7,
                   outlier.shape = NA) +
      geom_jitter(aes(color = .data[[group_var]]),
                  position = position_jitterdodge(0.15, dodge.width = dodge_val),
                  alpha = 0.6) +
      geom_text(data = letters_df,
                aes(x = Site,
                    y = max_y * 1.05,
                    label = Letters,
                    color = Group,
                    group = Group),
                position = position_dodge(dodge_val),
                size = 5,
                fontface = "bold",
                inherit.aes = FALSE) +
      scale_fill_manual(values = colors) +
      scale_color_manual(values = colors) +
      theme_bw() +
      ggtitle(paste("Grara —", m))
    
    ggsave(file.path(save_path,
                     paste0("alpha_",m,"_T1vsT2_within_",prefix,".png")),
           p, width = 9, height = 6, dpi = 300)
  }
  
  ##########################################################
  # SAVE ALL STATS
  ##########################################################
  final_stats <- bind_rows(all_stats)
  
  write.csv(final_stats,
            file.path(save_path,
                      paste0("All_Metrics_site1vssite2_within_",prefix,"_statistics.csv")),
            row.names=FALSE)
}

############################################################
# RUN FOR Plant_type
############################################################
run_site_comparison(
  data = alp,
  group_var = "Plant_type",
  colors = plant_cols,
  save_path = plant_path,
  prefix = "PlantType"
)

############################################################
# RUN FOR Sample_type
############################################################
run_site_comparison(
  data = alp,
  group_var = "Sample_type",
  colors = sample_cols,
  save_path = sample_path,
  prefix = "SampleType"
)

cat("DONE — Plant_type and Sample_type analysis completed correctly\n")

