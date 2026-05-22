###################################################################
# FULL ANCOMBC2 PIPELINE — COUNTRY + GLOBAL
# GLOBAL MODEL: Group + Region (NO Country)
###################################################################

suppressPackageStartupMessages({
  library(phyloseq)
  library(ANCOMBC)
  library(dplyr)
  library(ggplot2)
  library(ComplexHeatmap)
  library(RColorBrewer)
  library(UpSetR)
})

base_dir <- "/home/bio/Genomics/dada2_github/hassan_ianani/parkinson/meta_analysis"
setwd(base_dir)

root_dir <- "result_and_plot/ancombc"
dir.create(root_dir, recursive=TRUE, showWarnings=FALSE)

###################################################################
# LOAD DATA (GLOBAL PS IS GUARANTEED CORRECT)
###################################################################
ps1 <- readRDS("physeq_obj_PRK.rds")
ps  <- subset_samples(ps1, Origin == "Gut")  # <-- GLOBAL DATA IS CORRECT
head(sample_data(ps))
valid_ranks <- c("Kingdom","Phylum","Class","Order","Family","Genus","Species")
tax <- as.data.frame(tax_table(ps))
bad_cols <- setdiff(colnames(tax), valid_ranks)
if (length(bad_cols)>0) {
  tax <- tax[, valid_ranks, drop=FALSE]
  tax_table(ps) <- as.matrix(tax)
}

sample_data(ps)$Group <- factor(sample_data(ps)$Condition)

###################################################################
# FUNCTION: run ANCOMBC2 (DO NOT TOUCH THIS LOGIC)
###################################################################
run_ancom <- function(ps_in, analysis_name, is_global=FALSE){
  
  message("\n==============================")
  message("RUNNING ANCOMBC2: ", analysis_name)
  message("==============================\n")
  
  out_dir <- file.path(root_dir, analysis_name)
  dir.create(out_dir, recursive=TRUE, showWarnings=FALSE)
  
  ##############################
  # 1. FILTERING
  ##############################
  ps2 <- prune_samples(sample_sums(ps_in) > 200, ps_in)
  ps2 <- prune_taxa(taxa_sums(ps2) > 0, ps2)
  
  ps_glom <- tax_glom(ps2, taxrank="Genus")
  
  tax <- tax_table(ps_glom)
  vals <- as.character(tax[, "Genus"])
  vals[vals=="" | is.na(vals)] <- "Unclassified"
  tax[, "Genus"] <- vals
  tax_table(ps_glom) <- tax
  
  ps_glom <- prune_taxa(taxa_sums(ps_glom) > 10, ps_glom)
  prev <- apply(otu_table(ps_glom),1,function(x) sum(x>0)/nsamples(ps_glom))
  ps_filt <- prune_taxa(prev > 0.01, ps_glom)
  
  sample_data(ps_filt)$Group <- factor(sample_data(ps_filt)$Condition)
  
  ##############################
  # 2. REGION LOGIC
  ##############################
  meta_local <- as(sample_data(ps_filt),"data.frame")
  n_regions <- length(unique(meta_local$Region))
  use_region <- n_regions >= 2
  
  if (!is_global) {
    if (use_region) fix_formula <- "Group + Region"
    else            fix_formula <- "Group"
  } else {
    sample_data(ps_filt)$Region <- factor(sample_data(ps_filt)$Region)
    fix_formula <- "Group + Region"
  }
  
  ##############################
  # 3. RUN ANCOMBC2
  ##############################
  ancom_out <- ancombc2(
    data        = ps_filt,
    tax_level   = "Genus",
    fix_formula = fix_formula,
    p_adj_method = "fdr"
  )
  
  all_cols <- colnames(ancom_out$res)
  
  beta_col <- grep("lfc_Group", all_cols, value=TRUE)[1]
  se_col   <- grep("se_Group",  all_cols, value=TRUE)[1]
  W_col    <- grep("W_Group",   all_cols, value=TRUE)[1]
  p_col    <- grep("p_Group",   all_cols, value=TRUE)[1]
  q_col    <- grep("q_Group",   all_cols, value=TRUE)[1]
  diff_col <- grep("diff_Group",all_cols, value=TRUE)[1]
  
  res_df <- data.frame(
    taxon = ancom_out$res$taxon,
    beta  = ancom_out$res[[beta_col]],
    se    = ancom_out$res[[se_col]],
    W     = ancom_out$res[[W_col]],
    p_val = ancom_out$res[[p_col]],
    q_val = ancom_out$res[[q_col]],
    diff  = as.logical(ancom_out$res[[diff_col]])
  )
  
  write.csv(res_df, file.path(out_dir,"ancombc_table.csv"), row.names=FALSE)
  
  ###############################################################
  # 4. ORIGINAL PLOTS (IMPROVED SIZES)
  ###############################################################
  
  ## Volcano (bigger)
  p_vol <- ggplot(res_df, aes(beta, -log10(q_val))) +
    geom_point(aes(color = diff), size=4, alpha=0.8) +
    scale_color_manual(values=c("grey","red")) +
    theme_bw(base_size = 18)
  ggsave(file.path(out_dir,"ancombc_volcano.pdf"), p_vol, width=10,height=8)
  ggsave(file.path(out_dir,"ancombc_volcano.jpeg"), p_vol, width=10,height=8)
  
  ## MA-like (bigger)
  mean_abund <- taxa_sums(ps_filt)
  ma_df <- data.frame(
    taxon = names(mean_abund),
    mean_abund = log10(mean_abund+1)
  ) %>% left_join(res_df, by="taxon")
  
  p_ma <- ggplot(ma_df, aes(mean_abund, beta)) +
    geom_point(aes(color=diff), size=4, alpha=0.8) +
    theme_bw(base_size = 18)
  ggsave(file.path(out_dir,"ancombc_MAplot.pdf"), p_ma, width=10,height=8)
  ggsave(file.path(out_dir,"ancombc_MAplot.jpeg"), p_ma, width=10,height=8)
  
  ## Heatmap sig (bigger)
  sig_taxa <- res_df$taxon[res_df$diff]
  if (length(sig_taxa) > 0) {
    mat <- as.matrix(otu_table(prune_taxa(sig_taxa, ps_filt)))
    
    pdf(file.path(out_dir,"ancombc_heatmap_sig.pdf"), width=12,height=10)
    Heatmap(mat, name="Abundance")
    dev.off()
    
    jpeg(file.path(out_dir,"ancombc_heatmap_sig.jpeg"), width=1600,height=1400)
    Heatmap(mat, name="Abundance")
    dev.off()
  }
  
  ## Boxplots (fixed facet size)
  if (length(sig_taxa) > 0) {
    top_taxa <- head(sig_taxa, min(12,length(sig_taxa)))
    dfb <- psmelt(ps_filt)
    dfb <- dfb[dfb$OTU %in% top_taxa,]
    
    p_box <- ggplot(dfb, aes(Group, Abundance, fill=Group)) +
      geom_boxplot(outlier.alpha = 0.4) +
      facet_wrap(~ OTU, scales="free_y") +
      theme_bw(base_size = 18) +
      theme(
        strip.text = element_text(size=14),
        axis.text.x = element_text(angle=45, hjust=1),
        panel.spacing = unit(1, "lines")
      )
    
    ggsave(file.path(out_dir,"ancombc_boxplots.pdf"), p_box, width=18,height=12)
    ggsave(file.path(out_dir,"ancombc_boxplots.jpeg"), p_box, width=18,height=12)
  }
  
  ###############################################################
  # 5. NEW PLOTS (BIG & CLEAR)
  ###############################################################
  
  ### 2 — Structural Zero Heatmap
  if (!is.null(ancom_out$zero_ind)) {
    zero_mat <- ancom_out$zero_ind
    
    pdf(file.path(out_dir,"structural_zero_heatmap.pdf"), width=12,height=10)
    Heatmap(zero_mat, name="Zero(1)/Non-zero(0)")
    dev.off()
    
    jpeg(file.path(out_dir,"structural_zero_heatmap.jpeg"), width=1600,height=1400)
    Heatmap(zero_mat, name="Zero(1)/Non-zero(0)")
    dev.off()
  }
  
  ### 4 — Effect Size Density Plot
  p_den <- ggplot(res_df, aes(beta)) +
    geom_density(fill="steelblue", alpha=0.6) +
    theme_bw(base_size = 18)
  ggsave(file.path(out_dir,"effect_size_density.pdf"), p_den, width=10,height=8)
  ggsave(file.path(out_dir,"effect_size_density.jpeg"), p_den, width=10,height=8)
  
  ### 5 — Manhattan Plot (Bigger)
  tax_levels <- tax_table(ps_glom)[res_df$taxon,"Phylum"]
  man_df <- data.frame(
    taxon=res_df$taxon,
    q=-log10(res_df$q_val),
    phylum=as.character(tax_levels)
  )
  
  p_man <- ggplot(man_df, aes(taxon, q, color=phylum)) +
    geom_point(size=3, alpha=0.8) +
    theme_bw(base_size = 16) +
    theme(axis.text.x=element_blank())
  
  ggsave(file.path(out_dir,"manhattan_plot.pdf"), p_man, width=20,height=10)
  ggsave(file.path(out_dir,"manhattan_plot.jpeg"), p_man, width=20,height=10)
  
  message("✔ Done: ", analysis_name)
}


###################################################################
# RUN PER COUNTRY
###################################################################
countries <- sort(unique(sample_data(ps)$Country))

all_country_results <- list()

for (ct in countries) {
  
  ps_ct <- subset_samples(ps, Country == ct)
  ps_ct <- prune_taxa(taxa_sums(ps_ct) > 0, ps_ct)
  
  if (length(unique(sample_data(ps_ct)$Condition)) < 2) next
  
  run_ancom(ps_ct, analysis_name = ct, is_global = FALSE)
  
  res_file <- file.path(root_dir, ct, "ancombc_table.csv")
  all_country_results[[ct]] <- read.csv(res_file)
}


###################################################################
# GLOBAL  — NOW GUARENTEED TO USE REAL GLOBAL DATA
###################################################################
run_ancom(ps, analysis_name = "Global", is_global = TRUE)



###########################################################
# ===== CROSS-COUNTRY ANALYSIS =====
###########################################################
cross_dir <- file.path(root_dir,"CrossCountry")
dir.create(cross_dir, showWarnings=FALSE)

###########################################################
# 7 — Build Cross-Country Effect Size Matrix
###########################################################
eff_mat_list <- lapply(names(all_country_results), function(ct) {
  df <- all_country_results[[ct]]
  
  # skip empty or invalid results
  if (is.null(df) || nrow(df)==0) return(NULL)
  
  tmp <- data.frame(taxon=df$taxon)
  tmp[[ct]] <- df$beta
  return(tmp)
})

# remove NULLs
eff_mat_list <- eff_mat_list[!sapply(eff_mat_list, is.null)]

# merge all countries
eff_mat <- Reduce(function(a,b) merge(a,b,by="taxon",all=TRUE), eff_mat_list)

# REMOVE taxa that are ALL NA across countries
eff_mat <- eff_mat[rowSums(is.na(eff_mat[,-1])) < ncol(eff_mat)-1, ]

# REPLACE remaining NA with 0 (neutral effect)
eff_mat[is.na(eff_mat)] <- 0

# convert to matrix
rownames(eff_mat) <- eff_mat$taxon
eff_mat2 <- as.matrix(eff_mat[, -1, drop=FALSE])

###########################################################
# Draw heatmap safely
###########################################################
pdf(file.path(cross_dir,"cross_country_effect_heatmap.pdf"), width=12,height=30)
Heatmap(eff_mat2, name="Beta", na_col="white")
dev.off()

jpeg(file.path(cross_dir,"cross_country_effect_heatmap.jpeg"), width=2000,height=3000,res=110)
Heatmap(eff_mat2, name="Beta", na_col="white")
dev.off()


###########################################################
# 8 — Upset Plot (FIXED VERSION)
###########################################################
sig_list <- lapply(all_country_results, function(df) df$taxon[df$diff])

upset_data <- fromList(sig_list)

pdf(file.path(cross_dir,"upset_significant_taxa.pdf"), width=10,height=8)
UpSetR::upset(upset_data, order.by="freq")
dev.off()

jpeg(file.path(cross_dir,"upset_significant_taxa.jpeg"), width=1000,height=800,res=300)
UpSetR::upset(upset_data, order.by="freq")
dev.off()

###################################################################
message("\n🎉 ALL ANALYSES COMPLETED — INCLUDING NEW PLOTS.\n")
###################################################################
