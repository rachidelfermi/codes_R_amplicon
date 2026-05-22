#!/usr/bin/env Rscript

suppressPackageStartupMessages({
  library(phyloseq)
  library(ggplot2)
  library(microbiome)
  library(dplyr)
  library(tidyr)
  library(fs)
})

############################################################
# PARAMETERS
############################################################
tax_level <- "Genus"
TOP_N     <- 20

############################################################
# PATHS
############################################################
path <- "/home/bio/Genomics/dada2_github/salma_harmala/ITS/results"

setwd(path)

outdir <- file.path("..", "result_and_plot",
                    "Base_diversity",
                    "composition_plot_harmala")
dir_create(outdir)

############################################################
# LOAD PHYLOSEQ
############################################################
ps <- readRDS("phyloseq_harmala.rds")
# CLEAN METADATA
############################################################
meta <- data.frame(sample_data(ps))

meta$Year <- trimws(meta$Year)
meta$Year <- gsub("Fisrt year", "First year", meta$Year)
meta$Compartment <- trimws(meta$Compartment)

meta <- meta[meta$Compartment != "Seeds", ]

ps <- prune_samples(rownames(meta), ps)
sample_data(ps) <- meta

############################################################
# SUBSET YEAR
############################################################


ps <- prune_samples(sample_sums(ps) > 0, ps)
ps <- prune_taxa(taxa_sums(ps) > 0, ps)

############################################################
# TRANSFORM
############################################################
ps_rel <- microbiome::transform(ps, "compositional")
ps_glm <- tax_glom(ps_rel, taxrank = tax_level, NArm = TRUE)

g <- psmelt(ps_glm) %>%
  as_tibble() %>%
  mutate(
    Compartment = factor(Compartment),
    Year        = factor(trimws(Year)),
    !!tax_level := as.character(.data[[tax_level]])
  )

############################################################
# TOP TAXA
############################################################
taxa_totals <- g %>%
  group_by(!!sym(tax_level)) %>%
  summarise(total = sum(Abundance), .groups = "drop") %>%
  arrange(desc(total))

top_taxa <- head(taxa_totals[[tax_level]], TOP_N)

g <- g %>%
  mutate(
    taxon_plot = if_else(.data[[tax_level]] %in% top_taxa,
                         .data[[tax_level]],
                         "Others"),
    taxon_plot = factor(taxon_plot,
                        levels = c(top_taxa, "Others"))
  )

############################################################
# COLOR
############################################################

base_cols <- c(
  "#E31A1C",  # 1. Strong Red
  "#1F78B4",  # 2. Strong Blue
  "#33A02C",  # 3. Strong Green
  "#FF7F00",  # 4. Vivid Orange
  "#6A3D9A",  # 5. Deep Purple
  "#E7298A",  # 7. Vibrant Pink
  "#E6AB02",  # 8. Mustard Yellow
  "#17BECF",  # 9. Cyan
  "#D95F02",  # 10. Burnt Orange
  "#733635",  # 11. Olive Green
  "#A6761D",  # 12. Dark Brown
  "#666666",  # 13. Dark Grey
  "#F781BF",  # 14. Light Pink
  "#A6CEE3",  # 15. Light Sky Blue
  "#A6D854",  # 16. Lime Green
  "#FDBF6F",  # 17. Light Orange
  "#CAB2D6",  # 18. Lavender
  "#1B9E77",  # 6. Teal
  "#FB9A99",  # 19. Salmon / Light Red
  "#B2DF8A",  # 20. Light Green
  "#8DA0CB",  # 21. Soft Periwinkle
  "#B56917",  # 22. Tan / Sand
  "#FFD92F",  # 23. Warm Yellow
  "#66C2A5",  # 24. Mint
  "#FC8D62",  # 25. Peach
  "#7570B3",  # 26. Muted Purple
  "#377EB8",  # 27. Medium Blue
  "#A65628",  # 28. Red-Brown
  "#B3B3B3",  # 29. Light Grey
  "#984EA3"   # 30. Vivid Purple
)


pal <- setNames(
  base_cols[seq_len(min(length(base_cols),
                        length(levels(g$taxon_plot))))],
  levels(g$taxon_plot)[seq_len(min(length(base_cols),
                                   length(levels(g$taxon_plot))))]
)

# Force Others to neutral grey
pal["Others"] <- "#D9D9D9"
############################################################
# =========================
# PLOT 1 — COMPARTMENT PER YEAR
# =========================
############################################################
df_comp <- g %>%
  group_by(Year, Compartment, taxon_plot) %>%
  summarise(rel_abund = mean(Abundance), .groups = "drop") %>%
  group_by(Year, Compartment) %>%
  mutate(rel_abund = rel_abund / sum(rel_abund)) %>%
  ungroup()

# 🔥 Nature-style stacked barplot
bar_width <- 0.8
# 🔥 reduce spacing between categories
p1 <- ggplot(df_comp,
             aes(x = Compartment,
                 y = rel_abund,
                 fill = taxon_plot)) +
  
  geom_bar(
    stat = "identity",
    width = 0.85   # 🔥 larger width = smaller gaps
  ) +
  
  facet_wrap(
    ~Year,
    ncol = 1,
    strip.position = "top"
  ) +
  
  # 🔥 remove extra space at plot borders
  scale_x_discrete(expand = c(0.02, 0.02)) +
  
  scale_fill_manual(values = pal, name = tax_level) +
  
  labs(
    x = "Compartment",
    y = "Relative abundance"
  ) +
  
  coord_cartesian(ylim = c(0,1)) +
  
  theme_classic(base_size = 16) +
  
  theme(
    strip.background = element_blank(),
    
    strip.text = element_text(
      face = "bold",
      colour = "black",
      size = 18
    ),
    
    axis.title = element_text(
      face = "bold",
      colour = "black",
      size = 18
    ),
    
    axis.text = element_text(
      face = "bold",
      colour = "black",
      size = 14
    ),
    
    legend.title = element_text(
      face = "bold.italic",
      colour = "black",
      size = 18
    ),
    
    legend.text = element_text(
      face = "bold.italic",
      colour = "black",
      size = 14
    ),
    
    panel.spacing = unit(0.2, "lines"),
    plot.margin = margin(5,5,5,5),
    
    axis.line = element_line(
      colour = "black",
      linewidth = 0.8
    )
  )

print(p1)
############################################################
# =========================
# PLOT 2 — YEAR COMPARISON
# =========================
############################################################
df_year <- g %>%
  group_by(Year, taxon_plot) %>%
  summarise(rel_abund = mean(Abundance), .groups = "drop") %>%
  group_by(Year) %>%
  mutate(rel_abund = rel_abund / sum(rel_abund)) %>%
  ungroup()

p2 <- ggplot(df_year,
             aes(x = Year,
                 y = rel_abund,
                 fill = taxon_plot)) +
  geom_bar(stat = "identity", width = 0.9) +
  scale_fill_manual(values = pal, name = tax_level) +
  labs(title = "",
       x = "Year",
       y = "Relative abundance") +
  theme_bw() +
  theme(
    panel.grid = element_blank(),
    axis.title = element_text(face = "bold",size = 14),        # 🔥 added
    axis.text  = element_text(face = "bold", size = 11),        # 🔥 added
    axis.text.x = element_text(angle = 0,  face = "bold")
  ) +
  coord_cartesian(ylim = c(0,1))

print(p2)

############################################################
# SAVE
############################################################
fname_prefix <- paste0("Top", TOP_N, "_", tolower(tax_level))

ggsave(file.path(outdir, paste0("compartment_per_year_", fname_prefix, ".png")),
       p1, width = 10, height = 8, dpi = 600)

ggsave(file.path(outdir, paste0("year_comparison_", fname_prefix, ".png")),
       p2, width = 8, height = 5, dpi = 300)

saveRDS(p1, file.path(outdir, paste0("compartment_per_year_", fname_prefix, ".rds")))
saveRDS(p2, file.path(outdir, paste0("year_comparison_", fname_prefix, ".rds")))

write.csv(df_comp,
          file.path(outdir, paste0("compartment_per_year_", fname_prefix, ".csv")),
          row.names = FALSE)

write.csv(df_year,
          file.path(outdir, paste0("year_comparison_", fname_prefix, ".csv")),
          row.names = FALSE)

message("Saved to: ", outdir)

