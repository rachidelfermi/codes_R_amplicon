############################################################
# MANTEL TEST – SAMUEL PROJECT
# Microbiome vs Soil Physico-Chemical
# Subset: Grara
# Match: ID (env) ↔ Exp_ID (phyloseq)
############################################################

suppressPackageStartupMessages({
  library(tidyverse)
  library(phyloseq)
  library(vegan)
  library(linkET)
})

############################################################
# 1️⃣ PATHS
############################################################

base_path <- "/home/bio/Genomics/dada2_github/bulbul/samuel"
setwd(base_path)

ps_file  <- "phyloseq_genus_res_merged_SiteRenamed.rds"
env_file <- "Soil_Physico_Chemical.csv"

out_dir <- file.path(base_path, "result_and_plot", "mantel_grara")
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)

############################################################
# 2️⃣ LOAD ENVIRONMENTAL DATA
############################################################

env_data <- read.csv(env_file,
                     sep = "\t",
                     stringsAsFactors = FALSE,
                     check.names = FALSE)

# Keep only Grara
env_data <- env_data %>%
  filter(Ecosystem == "Grara")

# Replace "< LQ" with NA
env_data[env_data == "< LQ"] <- NA

# Convert comma decimals to numeric
env_data <- env_data %>%
  mutate(across(
    -c(ID, Ecosystem, Site),
    ~ as.numeric(gsub(",", ".", .))
  ))

# Set rownames = ID
env_data <- env_data %>%
  column_to_rownames("ID")

############################################################
# CLEAN ENVIRONMENTAL VARIABLE NAMES
############################################################
# Keep only numeric columns
env_numeric <- env_data %>%
  select(where(is.numeric))

colnames(env_numeric) <- colnames(env_numeric) %>%
  gsub(" \\(.*?\\)", "", .) %>%   # remove anything inside parentheses
  gsub("%", "", .) %>%            # remove %
  gsub(" ", "_", .)               # replace spaces with _


############################################################
# 3️⃣ LOAD PHYLOSEQ & SUBSET GRARA
############################################################

ps <- readRDS(ps_file)

ps <- subset_samples(ps, Ecosystem == "Grara")
ps <- prune_samples(sample_sums(ps) > 0, ps)

############################################################
# 4️⃣ MATCH ID ↔ Exp_ID
############################################################

# Extract OTU matrix properly
otu_mat <- as(otu_table(ps), "matrix")

if (taxa_are_rows(ps)) {
  otu_mat <- t(otu_mat)
}

species_data <- as.data.frame(otu_mat)

# Extract metadata
sample_df <- data.frame(sample_data(ps))
sample_df$SampleName <- rownames(sample_df)

# Add Exp_ID to species table
species_data <- species_data %>%
  rownames_to_column("SampleName") %>%
  left_join(sample_df[, c("SampleName", "Exp_ID", "Site")],
            by = "SampleName")

# Find common IDs
common_ids <- intersect(species_data$Exp_ID,
                        rownames(env_numeric))

# Filter both
species_data <- species_data %>%
  filter(Exp_ID %in% common_ids)

env_numeric <- env_numeric[common_ids, ]

# Order identically
species_data <- species_data %>%
  arrange(match(Exp_ID, common_ids))

############################################################
# 5️⃣ PREPARE MICROBIOME MATRIX
############################################################

species_matrix <- species_data %>%
  select(-SampleName, -Exp_ID, -Site) %>%
  as.matrix()

# Relative abundance
species_matrix <- decostand(species_matrix, method = "total")

############################################################
# 6️⃣ STANDARDIZE ENVIRONMENT
############################################################

env_scaled <- scale(env_numeric)

############################################################
# 7️⃣ MANTEL TEST PER SITE
############################################################
table(species_data$Site)
table(sample_df_ordered$Site)
table(env_data$Site)
length(common_ids)
common_ids
# Build site index
sample_df_ordered <- species_data %>%
  select(SampleName, Exp_ID, Site) %>%
  arrange(match(Exp_ID, common_ids))

sample_df_ordered$Index <- 1:nrow(sample_df_ordered)

indices_by_site <- sample_df_ordered %>%
  group_by(Site) %>%
  summarise(Indices = list(Index))


spec_select_list <- list(
  Site1 = c(1, 2, 3),
  Site2 = c(4, 5, 6)
)

str(spec_select_list)

# Run Mantel per Site
mantel_result <- mantel_test(
  spec = species_matrix,
  env  = env_scaled,
  method = "spearman",
  mantel_fun = "mantel",
  spec_select = spec_select_list
)

print(mantel_result)

############################################################
# 8️⃣ CLEAN VISUALIZATION
############################################################

cor2 <- correlate(env_numeric)

cor2$r[is.na(cor2$r)] <- NA
cor2$p[is.na(cor2$p)] <- 1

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
  
  geom_couple(
    data = mantel_result,
    aes(colour = p),size = 0.8, # size = r),
    curvature = 0.2
  ) +

  scale_fill_gradientn(colours = c("#610214", "#d05646", "#f5f4f4", "#569cc7", "#0b3b71"),
                       limits = c(-1, 1)) +
  
  theme_minimal() +
  theme(
    axis.text.x = element_text(
      angle = 90,
      hjust = 0,
      vjust = 0.5,
      face = "bold"   # <-- make bold
    ),
    axis.text.y = element_text(
      face = "bold"   # <-- left side labels bold too
    ),
    axis.title = element_blank()
  )
p

############################################################
# 9️⃣ SAVE
############################################################

ggsave(file.path(out_dir, "Mantel_Grara_Site1_Site2.png"),
       p, width = 10, height = 8, dpi = 300)

write.csv(
  mantel_result,
  file = file.path(out_dir, "Mantel_Grara_Site1_Site2.csv"),
  row.names = FALSE
)
