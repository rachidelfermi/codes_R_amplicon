#!/usr/bin/env Rscript

suppressPackageStartupMessages({
  library(ggplot2)
  library(tidyr)
  library(phyloseq)
  library(dplyr)
  library(fs)
  library(microeco)
  library(tibble)
})

#---------------------- Paths ----------------------#
path <- "/home/bio/Genomics/dada2_github/salma_harmala/ITS/results"
outpath <- file.path(path, "funguild_First_year")
dir_create(outpath)
setwd(path)

#---------------------- Load ----------------------#
ps <- readRDS("phyloseq_harmala.rds")

#---------------------- SUBSET YEAR ----------------------#
ps <- subset_samples(ps, Year == "First year")

#---------------------- Clean ----------------------#
ps <- prune_samples(sample_sums(ps) > 0, ps)

#---------------------- REMOVE SEEDS ----------------------#
ps <- subset_samples(ps, Compartment != "Seeds")

#---------------------- Keep valid compartments ----------------------#
meta <- data.frame(sample_data(ps))

valid_groups <- meta %>%
  group_by(Compartment) %>%
  summarise(n = n(), .groups = "drop") %>%
  filter(n > 1)

print(valid_groups)

ps <- subset_samples(ps, Compartment %in% valid_groups$Compartment)

if(nsamples(ps) < 2){
  stop("Not enough samples after filtering")
}

#---------------------- Filter taxa (RELAXED) ----------------------#
ps <- prune_taxa(taxa_sums(ps) > 0, ps)

#---------------------- Extract OTU + TAX ----------------------#
otu <- as.data.frame(otu_table(ps))
if(!taxa_are_rows(ps)){
  otu <- t(otu)
}
otu <- as.data.frame(otu)
tax <- as.data.frame(tax_table(ps))

cat("OTU dim:", dim(otu), "\n")
cat("TAX dim:", dim(tax), "\n")

#---------------------- microeco ----------------------#
dataset <- microtable$new(
  sample_table = sample_data(ps),
  otu_table = otu,
  tax_table = tax
)

#---------------------- FUNGuild ----------------------#
t2 <- trans_func$new(dataset)
t2$cal_spe_func()
funguild_data <- t2$res_spe_func_raw_funguild

write.csv(funguild_data,
          file.path(outpath, "funguild.csv"),
          row.names = FALSE)

#---------------------- Merge abundance ----------------------#
otu_df <- otu %>%
  rownames_to_column("ASV")

funguild_data$ASV <- rownames(funguild_data)

funguild_abund <- left_join(funguild_data, otu_df, by = "ASV")

funguild_long <- funguild_abund %>%
  pivot_longer(
    cols = all_of(sample_names(ps)),
    names_to = "Sample",
    values_to = "Abundance"
  ) %>%
  mutate(
    trophicMode = ifelse(is.na(trophicMode) | trophicMode == "", "Unassigned", trophicMode),
    Abundance = as.numeric(Abundance)
  )

#---------------------- Metadata ----------------------#
meta_ps <- rownames_to_column(
  data.frame(sample_data(ps)), var = "Sample"
)

funguild_long <- left_join(funguild_long, meta_ps, by = "Sample")

#---------------------- Relative abundance (FIXED) ----------------------#
trophic_summary <- funguild_long %>%
  group_by(Compartment, Sample, trophicMode) %>%
  summarise(TotalAbundance = sum(Abundance), .groups = "drop") %>%
  group_by(Sample) %>%
  mutate(
    TotalSample = sum(TotalAbundance),
    RelAbundance = ifelse(TotalSample > 0,
                          TotalAbundance / TotalSample * 100,
                          0)
  ) %>%
  ungroup()

#---------------------- STAT TABLE ----------------------#
trophic_stats <- trophic_summary %>%
  group_by(Compartment, trophicMode) %>%
  summarise(
    Mean = mean(RelAbundance, na.rm = TRUE),
    SD = sd(RelAbundance, na.rm = TRUE),
    N = n(),
    .groups = "drop"
  )

write.csv(trophic_stats,
          file.path(outpath, "trophic_stats.csv"),
          row.names = FALSE)

#---------------------- DEBUG SOIL ----------------------#
print(
  trophic_stats %>% filter(Compartment == "Soil")
)

#---------------------- PLOT ----------------------#
p <- ggplot(trophic_stats,
            aes(x = Compartment, y = Mean, fill = trophicMode)) +
  geom_bar(stat = "identity") +
  theme_minimal(base_size = 14) +
  labs(title = "FUNGuild - First year",
       y = "Relative Abundance (%)",
       x = "Compartment") +
  scale_fill_brewer(palette = "Paired") +
  theme(axis.text.x = element_text(angle = 45, hjust = 1))

print(p)

ggsave(file.path(outpath, "barplot_funguild.pdf"),
       p, width = 7, height = 5)

ggsave(file.path(outpath, "barplot_funguild.jpeg"),
       p, width = 7, height = 5)

cat("\n=== DONE (HARMALA FIXED) ===\n")