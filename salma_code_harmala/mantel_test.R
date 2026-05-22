############################################################
# MANTEL LINKS — HARMALA
# Microbiome (Year groups) → Soil Variables
############################################################

rm(list = ls())

############################################################
## LIBRARIES
############################################################
suppressPackageStartupMessages({
  library(tidyverse)
  library(phyloseq)
  library(vegan)
  library(linkET)
  library(fs)
})

############################################################
## PATHS
############################################################
base_path <- "/home/bio/Genomics/dada2_github/salma_harmala/dada2"
setwd(base_path)

ps_file  <- "phyloseq_harmala.rds"
env_file <- "PCC_metadata soil.csv"

out_dir <- file.path(base_path, "..", "result_and_plot", "mantel_links_harmala")
dir_create(out_dir)

############################################################
## LOAD ENV DATA
############################################################
env_data <- read.csv(env_file,
                     sep = "\t",
                     stringsAsFactors = FALSE,
                     check.names = FALSE)

# Remove columns with NA
env_data <- env_data[, colSums(is.na(env_data)) == 0]

# Clean column names
colnames(env_data) <- colnames(env_data) %>%
  trimws() %>%
  gsub("\\(.*?\\)", "", .) %>%
  gsub("%", "", .) %>%
  gsub("\\s+", "_", .) %>%
  make.names()

# Replace <LQ
env_data[env_data == "< LQ"] <- NA

# Convert numeric
env_data <- env_data %>%
  mutate(across(
    -c(ID,  Year, Compartement),
    ~ as.numeric(gsub(",", ".", .))
  ))

# Set rownames
env_data$ID <- trimws(env_data$ID)
rownames(env_data) <- env_data$ID

############################################################
## LOAD PHYLOSEQ
############################################################
ps <- readRDS(ps_file)

meta <- data.frame(sample_data(ps))
meta$Year <- trimws(meta$Year)
meta$Year <- gsub("Fisrt year", "First year", meta$Year)
meta$Compartment <- trimws(meta$Compartment)

sample_data(ps) <- meta

# Keep Soil only
ps <- subset_samples(ps, Compartment == "Soil")
ps <- prune_samples(sample_sums(ps) > 0, ps)

############################################################
## OTU MATRIX
############################################################
otu_mat <- as(otu_table(ps), "matrix")
if (taxa_are_rows(ps)) otu_mat <- t(otu_mat)

species_df <- as.data.frame(otu_mat)

############################################################
## METADATA + MATCHING
############################################################
sample_df <- data.frame(sample_data(ps))
sample_df$Sample <- rownames(sample_df)

species_df <- species_df %>%
  rownames_to_column("Sample") %>%
  left_join(sample_df, by = "Sample")

species_df$ID <- trimws(species_df$Sample)

common_ids <- intersect(species_df$ID, rownames(env_data))

species_df <- species_df %>%
  filter(ID %in% common_ids)

env_sub <- env_data[common_ids, ]
env_sub <- env_sub[match(species_df$ID, rownames(env_sub)), ]

############################################################
## MICROBIOME MATRIX
############################################################
species_matrix <- species_df %>%
  dplyr::select(where(is.numeric)) %>%
  as.matrix()

species_matrix <- decostand(species_matrix, method = "total")

############################################################
## ENV MATRIX
############################################################
env_numeric <- env_sub %>%
  dplyr::select(where(is.numeric))

colnames(env_numeric) <- colnames(env_numeric) %>%
  trimws() %>%
  gsub("\\(.*?\\)", "", .) %>%
  gsub("%", "", .) %>%
  gsub("\\s+", "_", .) %>%
  make.names()

env_scaled <- scale(env_numeric)

############################################################
## BUILD YEAR GROUPS
############################################################
species_df_ordered <- species_df %>%
  arrange(match(ID, common_ids))

species_df_ordered$Index <- 1:nrow(species_df_ordered)

spec_select_list <- split(
  species_df_ordered$Index,
  species_df_ordered$Year
)

############################################################
## MANTEL TEST WITH GROUPS
############################################################
mantel_result <- mantel_test(
  spec = species_matrix,
  env  = env_scaled,
  method = "spearman",
  mantel_fun = "mantel",
  spec_select = spec_select_list
)

print(mantel_result)

############################################################
## ENV CORRELATION
############################################################
cor2 <- correlate(env_numeric)

cor2$r[is.na(cor2$r)] <- NA
cor2$p[is.na(cor2$p)] <- 1

############################################################
## FINAL PLOT (LINKS)
############################################################
p <- qcorrplot(
  cor2,
  grid_col = "grey85",
  type = "upper",
  diag = FALSE
) +
  
  geom_square() +
  
  geom_mark(
    only_mark = TRUE,
    sig_level = c(0.05, 0.01, 0.001),
    sig_thres = 0.05,
    mark = c("*", "**", "***"),
    colour = "black",
    size = 5
  ) +
  
  # 🔥 KEY PART: LINKS
  geom_couple(
    data = mantel_result,
    aes(colour = p, size = r),
    curvature = 0.2
  ) +
  
  scale_size(range = c(0.5, 2)) +
  
  scale_colour_gradient(
    low = "#e31a1c",
    high = "#1f78b4"
  ) +
  
  theme_minimal() +
  theme(
    axis.text.x = element_text(angle = 90, face = "bold"),
    axis.text.y = element_text(face = "bold"),
    axis.title = element_blank()
  ) +
  
  labs(title = "Mantel Links")

print(p)

############################################################
## SAVE
############################################################
ggsave(
  file.path(out_dir, "Mantel_Links_Year.png"),
  p, width = 10, height = 8, dpi = 300
)

write.csv(
  mantel_result,
  file = file.path(out_dir, "Mantel_Links_Year.csv"),
  row.names = FALSE
)

