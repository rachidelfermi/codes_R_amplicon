############################################################
# Pathway Prediction (Level1 Only)
# Site1 – Top 30 pathways per Sample_type
############################################################

library(dplyr)
library(tidyr)
library(ggplot2)
library(readr)
library(fs)
library(forcats)
library(stringr)
library(tibble)

############################################################
# 1️⃣ Distinct 30-color palette
############################################################
top_30_distinct <- c(
  "#E31A1C","#1F78B4","#33A02C","#FF7F00","#6A3D9A",
  "#1B9E77","#E7298A","#E6AB02","#17BECF","#D95F02",
  "#66A61E","#A6761D","#666666","#F781BF","#A6CEE3",
  "#A6D854","#FDBF6F","#CAB2D6","#FB9A99","#B2DF8A",
  "#8DA0CB","#E5C494","#FFD92F","#66C2A5","#FC8D62",
  "#7570B3","#377EB8","#A65628","#B3B3B3","#984EA3"
)

############################################################
# 2️⃣ Paths
############################################################
base_path <- "/home/bio/Genomics/dada2_github/bulbul/samuel"
func_path <- file.path(base_path, "result_and_plot/Tax4Fun2")
out_path  <- file.path(func_path,
                       "pathway_Level1_Barplots_Site1")

dir_create(out_path)

############################################################
# 3️⃣ Load Metadata
############################################################
metadata <- read_delim(
  file.path(base_path, "Metadata_Bac_16S.csv"),
  delim = "\t",
  show_col_types = FALSE
)

metadata <- metadata %>%
  filter(Ecosystem == "Grara") %>%
  filter(Site == "Site1")

############################################################
# 4️⃣ Load Level1 Pathway File
############################################################
pathway_df <- read_delim(
  file.path(func_path, "MERGED_pathway_level1_only.txt"),
  delim = "\t",
  show_col_types = FALSE
)

pathway_df <- as.data.frame(pathway_df)

rownames(pathway_df) <- pathway_df$level1
pathway_df$level1 <- NULL

############################################################
# 5️⃣ Match Samples
############################################################
common_samples <- intersect(metadata$ASV_ID,
                            colnames(pathway_df))

metadata <- metadata[metadata$ASV_ID %in% common_samples, ]
pathway_df <- pathway_df[, common_samples]
pathway_df <- pathway_df[, metadata$ASV_ID]

############################################################
# 6️⃣ Convert to Long
############################################################
pathway_long <- pathway_df %>%
  as.data.frame() %>%
  rownames_to_column("level1") %>%
  pivot_longer(-level1,
               names_to = "Sample",
               values_to = "Abundance") %>%
  left_join(metadata[, c("ASV_ID", "Sample_type")],
            by = c("Sample" = "ASV_ID"))

############################################################
# 7️⃣ Aggregate by Level1
############################################################
level1_summary <- pathway_long %>%
  group_by(level1, Sample_type) %>%
  summarise(mean_abundance = sum(Abundance),
            .groups = "drop")

############################################################
# 8️⃣ Generate Barplots + Save CSV per Sample_type
############################################################
sample_types <- unique(level1_summary$Sample_type)

for(st in sample_types){
  
  top30 <- level1_summary %>%
    filter(Sample_type == st) %>%
    arrange(desc(mean_abundance)) %>%
    slice_head(n = 30) %>%
    mutate(label = str_wrap(level1, width = 80))
  
  # Save CSV
  write.csv(top30,
            file.path(out_path,
                      paste0("Top30_Pathways_", st, ".csv")),
            row.names = FALSE)
  
  # Assign distinct colors
  top30$color_id <- factor(seq_len(nrow(top30)))
  
  p <- ggplot(top30,
              aes(x = fct_reorder(label, mean_abundance),
                  y = mean_abundance,
                  fill = color_id)) +
    geom_col() +
    scale_fill_manual(values = top_30_distinct[1:nrow(top30)]) +
    coord_flip() +
    theme_minimal(base_size = 12) +
    theme(
      legend.position = "none",
      axis.text.y = element_text(size = 8)
    ) +
    labs(title = paste("Top 30 Predicted Pathways -", st),
         x = "Pathway (Level1)",
         y = "Mean Relative Abundance")
  
  print(p)
  
  ggsave(file.path(out_path,
                   paste0("Top30_Pathways_", st, ".png")),
         p,
         width = 12,
         height = 12,
         units = "in",
         dpi = 600)
  
  ggsave(file.path(out_path,
                   paste0("Top30_Pathways_", st, ".pdf")),
         p,
         width = 12,
         height = 12,
         units = "in")
}

############################################################
# Done
############################################################