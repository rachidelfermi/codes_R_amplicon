# =========================
# Load packages
# =========================
library(tidyverse)
library(magrittr)
library(fs)
library(phyloseq)
library(vegan)

# =========================
# Paths
# =========================
path <- "~/Genomics/dada2_github/salma_harmala/dada2"
setwd(path)

ps <- readRDS("phyloseq_harmala.rds")

# Output
result_path <- file.path("..", "result_and_plot")
dir_create(result_path)

alpha_path <- file.path(result_path, "alpha_diversity")
dir_create(alpha_path)

# =========================
# Clean metadata
# =========================
meta <- data.frame(sample_data(ps))

meta$Year <- trimws(meta$Year)
meta$Compartment <- trimws(meta$Compartment)
meta$Year <- gsub("Fisrt year", "First year", meta$Year)

sample_data(ps) <- sample_data(meta)
sort(sample_sums(ps))
# =========================
# Filtering
# =========================
ps <- prune_samples(sample_sums(ps) > 1000, ps)
ps <- prune_taxa(taxa_sums(ps) > 0, ps)

# =========================
# Rarefaction
# =========================
min_depth <- min(sample_sums(ps))
cat("Minimum depth:", min_depth, "\n")

ps_rarefied <- rarefy_even_depth(ps, sample.size = min_depth, verbose = FALSE)

# =========================
# OTU table
# =========================
otu <- as.data.frame(t(otu_table(ps_rarefied)))

# =========================
# Alpha diversity
# =========================
Shannon <- diversity(otu, "shannon")
Simpson <- diversity(otu, "simpson")
Inv_Simpson <- diversity(otu, "invsimpson")

Richness <- specnumber(otu)
Chao1 <- estimateR(otu)[2, ]
ACE <- estimateR(otu)[4, ]

Pielou <- Shannon / log(Richness)
Simpson_evenness <- Inv_Simpson / Richness

alpha_df <- data.frame(
  Sample = rownames(otu),
  Shannon,
  Simpson,
  Inv_Simpson,
  Richness,
  Chao1,
  ACE,
  Pielou,
  Simpson_evenness
)

# Add metadata
alpha_df <- cbind(alpha_df,
                  sample_data(ps_rarefied)[alpha_df$Sample, ])

# Save table
write.csv(alpha_df,
          file.path(alpha_path, "alpha_metrics.csv"),
          row.names = FALSE)

# =========================
# Metrics
# =========================
metrics <- c("Shannon","Simpson","Inv_Simpson","Richness","Chao1","ACE")

# =========================
# 1. INTRA-YEAR TEST (Compartment within each Year)
# =========================
intra_results <- list()

for (yr in unique(alpha_df$Year)) {
  
  sub <- alpha_df %>% filter(Year == yr)
  
  for (m in metrics) {
    
    mod <- aov(as.formula(paste(m, "~ Compartment")), data = sub)
    tuk <- TukeyHSD(mod)
    
    df <- as.data.frame(tuk$Compartment)
    df$Metric <- m
    df$Year <- yr
    df$Comparison <- rownames(df)
    
    intra_results[[paste(yr, m)]] <- df
  }
}

intra_df <- bind_rows(intra_results)

write.csv(intra_df,
          file.path(alpha_path, "intra_year_compartment_stats.csv"),
          row.names = FALSE)

# =========================
# 2. GLOBAL TEST (Year vs Year pooled)
# =========================
global_results <- list()

for (m in metrics) {
  
  mod <- aov(as.formula(paste(m, "~ Year")), data = alpha_df)
  tuk <- TukeyHSD(mod)
  
  df <- as.data.frame(tuk$Year)
  df$Metric <- m
  df$Comparison <- rownames(df)
  
  global_results[[m]] <- df
}

global_df <- bind_rows(global_results)

write.csv(global_df,
          file.path(alpha_path, "global_year_stats.csv"),
          row.names = FALSE)

# =========================
# 3. PLOT
# =========================
plot_df <- alpha_df %>%
  pivot_longer(cols = all_of(metrics),
               names_to = "Metric",
               values_to = "Value")

p <- ggplot(plot_df, aes(x = Compartment, y = Value, fill = Compartment)) +
  geom_boxplot(outlier.shape = NA) +
  geom_jitter(width = 0.2, alpha = 0.5) +
  facet_grid(Metric ~ Year, scales = "free_y") +
  theme_bw() +
  scale_fill_brewer(palette = "Set2") +
  labs(x = "", y = "Alpha diversity") +
  theme(axis.text.x = element_text(angle = 45, hjust = 1))

print(p)
# Save plot
ggsave(file.path(alpha_path, "alpha_boxplot_year_compartment.png"),
       p, width = 15, height = 18)

saveRDS(p, file.path(alpha_path, "alpha_plot.rds"))
