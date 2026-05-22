############################################################
# PICRUSt2 Trait Profile — NATURE STYLE
############################################################

suppressPackageStartupMessages({
  library(phyloseq)
  library(dplyr)
  library(tidyr)
  library(ggplot2)
  library(readr)
  library(fs)
  library(stringr)
  library(tibble)
})

############################################################
# 1️⃣ PARAMETERS
############################################################
YEAR <- "First year"

############################################################
# 2️⃣ PATHS
############################################################
base_path    <- "~/Genomics/dada2_github/salma_harmala"
picrust_path <- file.path(base_path, "picrust")

out_path <- file.path(
  base_path,
  "result_and_plot",
  "PICRUSt2",
  "Trait_profile_group"
)

dir_create(out_path)

############################################################
# 3️⃣ LOAD METADATA
############################################################
ps <- readRDS(
  file.path(
    base_path,
    "dada2",
    "phyloseq_harmala.rds"
  )
)

metadata <- sample_data(ps) %>%
  data.frame(check.names = FALSE)

metadata <- metadata[
  ,
  colSums(!is.na(metadata)) > 0
]

metadata$Year <- trimws(metadata$Year)

metadata$Year <- gsub(
  "Fisrt year",
  "First year",
  metadata$Year
)

metadata$Compartment <- trimws(
  metadata$Compartment
)

metadata <- metadata %>%
  filter(
    Year == YEAR,
    Compartment != "Seeds"
  )

############################################################
# 4️⃣ LOAD METACYC
############################################################
path_df <- read_delim(
  file.path(
    picrust_path,
    "METACYC_path_abun_unstrat_descrip.tsv"
  ),
  delim = "\t",
  show_col_types = FALSE
)

colnames(path_df)[1] <- "Pathway"

############################################################
# ANNOTATION
############################################################
annotation <- path_df %>%
  dplyr::select(
    Pathway,
    description
  )

############################################################
# MATRIX
############################################################
path_mat <- path_df %>%
  dplyr::select(
    -description
  ) %>%
  column_to_rownames(
    "Pathway"
  )

############################################################
# 5️⃣ MATCH SAMPLES
############################################################
common_samples <- intersect(
  rownames(metadata),
  colnames(path_mat)
)

if(length(common_samples) < 3){
  stop("Not enough samples")
}

metadata <- metadata[
  common_samples,
  ,
  drop = FALSE
]

path_mat <- path_mat[
  ,
  common_samples
]

path_mat <- path_mat[
  ,
  rownames(metadata)
]

############################################################
# 6️⃣ LONG FORMAT
############################################################
path_long <- path_mat %>%
  as.data.frame() %>%
  rownames_to_column(
    "Pathway"
  ) %>%
  
  pivot_longer(
    -Pathway,
    names_to = "Sample",
    values_to = "Abundance"
  ) %>%
  
  left_join(
    metadata %>%
      rownames_to_column("Sample"),
    by = "Sample"
  ) %>%
  
  left_join(
    annotation,
    by = "Pathway"
  )

############################################################
# DEBUG
############################################################
cat(
  "Missing descriptions:",
  sum(is.na(path_long$description)),
  "\n"
)

############################################################
# 7️⃣ TRAIT MAPPING
############################################################
trait_map <- function(desc){
  
  desc <- tolower(desc)
  
  case_when(
    
    str_detect(
      desc,
      "degradation|catabolism|utilization"
    ) ~ "Degradation",
    
    str_detect(
      desc,
      "biosynthesis|synthesis"
    ) ~ "Biosynthesis",
    
    str_detect(
      desc,
      "glycolysis|tca cycle|tricarboxylic|pentose phosphate"
    ) ~ "Central_Metabolism",
    
    str_detect(
      desc,
      "fermentation|methanogenesis|anaerobic"
    ) ~ "Anaerobic",
    
    str_detect(
      desc,
      "transport|secretion|uptake"
    ) ~ "Transport",
    
    str_detect(
      desc,
      "cofactor|vitamin|folate|nad|thiamine"
    ) ~ "Cofactor_Metabolism",
    
    str_detect(
      desc,
      "nitrogen|nitrate|ammonia|urea"
    ) ~ "Nitrogen_Metabolism",
    
    str_detect(
      desc,
      "stress|detox|repair"
    ) ~ "Stress_Tolerance",
    
    TRUE ~ "Other"
  )
}

############################################################
# ADD CATEGORY
############################################################
path_long <- path_long %>%
  mutate(
    Category = trait_map(description)
  )

############################################################
# NORMALIZE
############################################################
path_long <- path_long %>%
  group_by(Sample) %>%
  
  mutate(
    RelAbundance = Abundance / sum(Abundance)
  ) %>%
  
  ungroup()

############################################################
# AGGREGATE
############################################################
plot_df <- path_long %>%
  
  group_by(
    Compartment,
    Category
  ) %>%
  
  summarise(
    RelAbundance = mean(RelAbundance),
    .groups = "drop"
  ) %>%
  
  group_by(Compartment) %>%
  
  mutate(
    RelAbundance =
      RelAbundance /
      sum(RelAbundance) * 100
  )

############################################################
# ORDER
############################################################
plot_df$Category <- factor(
  plot_df$Category,
  levels = c(
    "Central_Metabolism",
    "Anaerobic",
    "Biosynthesis",
    "Degradation",
    "Transport",
    "Nitrogen_Metabolism",
    "Cofactor_Metabolism",
    "Stress_Tolerance",
    "Other"
  )
)

############################################################
# UNIVERSAL COLORS
############################################################
base_cols <- c(
  "#E31A1C",
  "#1F78B4",
  "#33A02C",
  "#FF7F00",
  "#6A3D9A",
  "#E7298A",
  "#E6AB02",
  "#17BECF",
  "#D95F02"
)

cols <- setNames(
  base_cols,
  levels(plot_df$Category)
)

cols["Other"] <- "#D9D9D9"

############################################################
# 12️⃣ PLOT — NATURE STYLE
############################################################
p <- ggplot(
  plot_df,
  aes(
    x = Compartment,
    y = RelAbundance,
    fill = Category
  )
) +
  
  ##########################################################
# BARPLOT
##########################################################
geom_bar(
  stat = "identity",
  width = 0.85
) +
  
  ##########################################################
# REMOVE EXTRA SPACING
##########################################################
scale_x_discrete(
  expand = c(0.22, 0.02)
) +
  
  ##########################################################
# COLORS
##########################################################
scale_fill_manual(
  values = cols,
  name = "Functional category"
) +
  
  ##########################################################
# Y SCALE
##########################################################
coord_cartesian(
  ylim = c(0, 100)
) +
  
  scale_y_continuous(
    expand = c(0,0)
  ) +
  
  ##########################################################
# LABELS
##########################################################
labs(
  title = paste(
    "Functional Traits |",
    YEAR
  ),
  x = "Compartment",
  y = "Relative abundance (%)"
) +
  
  ##########################################################
# THEME
##########################################################
theme_classic(base_size = 16) +
  
  theme(
    
    ########################################################
    # AXIS TITLES
    ########################################################
    axis.title = element_text(
      face = "bold",
      colour = "black",
      size = 18
    ),
    
    ########################################################
    # AXIS TEXT
    ########################################################
    axis.text = element_text(
      face = "bold",
      colour = "black",
      size = 14
    ),
    
    ########################################################
    # LEGEND TITLE
    ########################################################
    legend.title = element_text(
      face = "bold",
      colour = "black",
      size = 18
    ),
    
    ########################################################
    # LEGEND TEXT
    ########################################################
    legend.text = element_text(
      face = "bold.italic",
      colour = "black",
      size = 14
    ),
    
    ########################################################
    # TITLE
    ########################################################
    plot.title = element_text(
      face = "bold",
      colour = "black",
      size = 18,
      hjust = 0.5
    ),
    
    ########################################################
    # SPACING
    ########################################################
    panel.spacing = unit(
      0.2,
      "lines"
    ),
    
    plot.margin = margin(
      5,5,5,5
    ),
    
    ########################################################
    # AXIS LINE
    ########################################################
    axis.line = element_line(
      colour = "black",
      linewidth = 0.8
    )
  )

print(p)

############################################################
# 13️⃣ SAVE
############################################################
write.csv(
  plot_df,
  file.path(
    out_path,
    paste0(
      "Trait_profile_GROUP_",
      YEAR,
      ".csv"
    )
  ),
  row.names = FALSE
)

ggsave(
  file.path(
    out_path,
    paste0(
      "Trait_profile_GROUP_",
      YEAR,
      ".png"
    )
  ),
  p,
  width = 9,
  height = 7,
  dpi = 600
)

saveRDS(
  p,
  file.path(
    out_path,
    paste0(
      "Trait_profile_GROUP_",
      YEAR,
      ".rds"
    )
  )
)

############################################################
# DONE
############################################################
cat(
  "\n✅ DONE:",
  YEAR,
  "\n"
)