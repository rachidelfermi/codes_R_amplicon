############################################################
# Tax4Fun2 Functional Ecology Profile
# SAMUEL DATA — KO LEVEL
# GROUPED BY PLANT TYPE
############################################################

suppressPackageStartupMessages({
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
ECOSYSTEM <- "Grara"

############################################################
# 2️⃣ PATHS
############################################################
base_path <- "/home/bio/Genomics/dada2_github/bulbul/samuel"

tax4fun_path <- file.path(
  base_path,
  "result_and_plot",
  "Tax4Fun2"
)

out_path <- file.path(
  base_path,
  "result_and_plot",
  "Tax4Fun2",
  "Functional_Ecology_PlantType"
)

dir_create(out_path)

############################################################
# 3️⃣ LOAD METADATA
############################################################
metadata <- read_delim(
  file.path(
    base_path,
    "nfcore_results/Metadata_Bac_16S.csv"
  ),
  delim = ",",
  show_col_types = FALSE
)

metadata <- metadata[, colSums(!is.na(metadata)) > 0]

metadata$Ecosystem  <- trimws(metadata$Ecosystem)
metadata$Plant_type <- trimws(metadata$Plant_type)

metadata <- metadata %>%
  filter(Ecosystem == ECOSYSTEM)

############################################################
# 4️⃣ LOAD KO TABLE
############################################################
ko_df <- read_delim(
  file.path(
    tax4fun_path,
    "MERGED_functional_prediction.txt"
  ),
  delim = "\t",
  show_col_types = FALSE
)

colnames(ko_df)[1] <- "KO"

############################################################
# KEEP ANNOTATION
############################################################
annotation <- ko_df %>%
  dplyr::select(KO, description)

############################################################
# CREATE MATRIX
############################################################
ko_mat <- ko_df %>%
  dplyr::select(-description) %>%
  column_to_rownames("KO")

############################################################
# 5️⃣ MATCH SAMPLES
############################################################
common_samples <- intersect(
  metadata$ASV_ID,
  colnames(ko_mat)
)

if(length(common_samples) < 3){
  stop("Not enough samples")
}

metadata <- metadata %>%
  filter(ASV_ID %in% common_samples)

rownames(metadata) <- metadata$ASV_ID

ko_mat <- ko_mat[, common_samples]

ko_mat <- ko_mat[, rownames(metadata)]

############################################################
# 6️⃣ LONG FORMAT
############################################################
ko_long <- ko_mat %>%
  as.data.frame() %>%
  rownames_to_column("KO") %>%
  pivot_longer(
    -KO,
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
    by = "KO"
  )

############################################################
# DEBUG
############################################################
cat(
  "Missing descriptions:",
  sum(is.na(ko_long$description)),
  "\n"
)

############################################################
# 7️⃣ FUNCTIONAL ECOLOGY TRAITS
############################################################
trait_map <- function(desc){
  
  desc <- tolower(desc)
  
  case_when(
    
    ########################################################
    # NITROGEN FIXATION
    ########################################################
    str_detect(desc,
               "nitrogenase|nif") ~
      "Nitrogen_Fixation",
    
    ########################################################
    # DENITRIFICATION
    ########################################################
    str_detect(desc,
               "nitrite reductase|nitrate reductase|nitrous-oxide reductase|nosz|nir|nar") ~
      "Denitrification",
    
    ########################################################
    # SULFUR METABOLISM
    ########################################################
    str_detect(desc,
               "sulfite reductase|sulfate adenylyltransferase|adenylylsulfate reductase|sulfurtransferase|sulfatase") ~
      "Sulfur_Metabolism",
    
    ########################################################
    # METHANOGENESIS
    ########################################################
    str_detect(desc,
               "methyl-coenzyme m reductase|methan") ~
      "Methanogenesis",
    
    ########################################################
    # HYDROGEN
    ########################################################
    str_detect(desc,
               "hydrogenase") ~
      "Hydrogen_Metabolism",
    
    ########################################################
    # CENTRAL CARBON
    ########################################################
    str_detect(desc,
               "glycolysis|pyruvate|malate dehydrogenase|isocitrate dehydrogenase|transketolase|transaldolase|phosphofructokinase|pyruvate kinase|succinate dehydrogenase") ~
      "Central_Carbon_Metabolism",
    
    ########################################################
    # CARBON DEGRADATION
    ########################################################
    str_detect(desc,
               "cellulase|endoglucanase|xylanase|beta-glucosidase|chitinase|amylase|glucoamylase|pectinesterase|polygalacturonase|mannan") ~
      "Carbon_Degradation",
    
    ########################################################
    # FERMENTATION
    ########################################################
    str_detect(desc,
               "alcohol dehydrogenase|lactate dehydrogenase|butanol dehydrogenase|formate dehydrogenase|acetate kinase|butyrate kinase|pyruvate decarboxylase") ~
      "Fermentation",
    
    ########################################################
    # PHOSPHORUS
    ########################################################
    str_detect(desc,
               "phosphatase|phytase|polyphosphate kinase") ~
      "Phosphorus_Metabolism",
    
    ########################################################
    # STRESS
    ########################################################
    str_detect(desc,
               "superoxide dismutase|glutathione|thioredoxin|peroxidase|oxidase|stress") ~
      "Stress_Response",
    
    ########################################################
    # XENOBIOTIC
    ########################################################
    str_detect(desc,
               "dioxygenase|monooxygenase|dehalogenase|mercuric reductase|arsenate reductase|catechol|biphenyl|salicylate") ~
      "Xenobiotic_Degradation",
    
    ########################################################
    # TRANSPORT
    ########################################################
    str_detect(desc,
               "transporter|transporting atpase|permease") ~
      "Transporters",
    
    ########################################################
    # MICROBIAL INTERACTION
    ########################################################
    str_detect(desc,
               "chemotaxis|flagellar|biofilm|motility") ~
      "Microbial_Interaction",
    
    ########################################################
    # LIPID
    ########################################################
    str_detect(desc,
               "fatty acid|lipase|phospholipase|acyltransferase|lipid") ~
      "Lipid_Metabolism",
    
    ########################################################
    # AMINO ACID
    ########################################################
    str_detect(desc,
               "aminotransferase|aminopeptidase|glutamate|arginine|lysine|methionine|histidine|tryptophan|deaminase") ~
      "Amino_Acid_Metabolism",
    
    ########################################################
    # DNA / REPAIR
    ########################################################
    str_detect(desc,
               "dna|rna polymerase|endonuclease|exonuclease|repair|methyltransferase|ribonucleotide reductase") ~
      "DNA_Replication_Repair",
    
    ########################################################
    # SECONDARY METABOLITES
    ########################################################
    str_detect(desc,
               "polyketide|antibiotic|betalactam|nonribosomal|phenazine") ~
      "Secondary_Metabolism",
    
    ########################################################
    # COFACTORS
    ########################################################
    str_detect(desc,
               "thiamine|riboflavin|folate|biotin|nad|coenzyme") ~
      "Cofactor_Vitamin_Metabolism",
    
    ########################################################
    # PHOTOSYNTHESIS
    ########################################################
    str_detect(desc,
               "photosystem|chlorophyll|rubisco|carbon fixation") ~
      "Photosynthesis",
    
    TRUE ~ "Other"
  )
}

############################################################
# APPLY TRAITS
############################################################
ko_long <- ko_long %>%
  mutate(
    Category = trait_map(description)
  )

############################################################
# FIX NA
############################################################
ko_long$Category[is.na(ko_long$Category)] <- "Other"

############################################################
# REMOVE OTHER
############################################################
ko_long <- ko_long %>%
  filter(Category != "Other")

############################################################
# DEBUG DISTRIBUTION
############################################################
print(table(ko_long$Category))

############################################################
# 8️⃣ NORMALIZE PER SAMPLE
############################################################
ko_long <- ko_long %>%
  group_by(Sample) %>%
  mutate(
    RelAbundance =
      Abundance / sum(Abundance)
  ) %>%
  ungroup()

############################################################
# 9️⃣ AGGREGATE PER PLANT TYPE
############################################################
plot_df <- ko_long %>%
  group_by(Plant_type, Category) %>%
  summarise(
    RelAbundance =
      mean(RelAbundance),
    .groups = "drop"
  ) %>%
  group_by(Plant_type) %>%
  mutate(
    RelAbundance =
      RelAbundance /
      sum(RelAbundance) * 100
  ) %>%
  ungroup()

############################################################
# 🔟 ORDER BY ABUNDANCE
############################################################
trait_order <- plot_df %>%
  group_by(Category) %>%
  summarise(
    Total = sum(RelAbundance),
    .groups = "drop"
  ) %>%
  arrange(desc(Total)) %>%
  pull(Category)

plot_df$Category <- factor(
  plot_df$Category,
  levels = trait_order
)

############################################################
# 11️⃣ COLORS
############################################################
cols <- c(
  "Central_Carbon_Metabolism"      = "#E31A1C",
  "Carbon_Degradation"             = "#1F78B4",
  "Fermentation"                   = "#33A02C",
  "Nitrogen_Fixation"              = "#FF7F00",
  "Denitrification"                = "#6A3D9A",
  "Sulfur_Metabolism"              = "#3C5488",
  "Methanogenesis"                 = "#E7298A",
  "Hydrogen_Metabolism"            = "#E6AB02",
  "Phosphorus_Metabolism"          = "#17BECF",
  "Amino_Acid_Metabolism"          = "#D95F02",
  "Lipid_Metabolism"               = "#F39B7F",
  "Transporters"                   = "#A6761D",
  "Microbial_Interaction"          = "#666666",
  "Stress_Response"                = "#F781BF",
  "DNA_Replication_Repair"         = "#A6CEE3",
  "Secondary_Metabolism"           = "#A6D854",
  "Cofactor_Vitamin_Metabolism"    = "#FDBF6F",
  "Photosynthesis"                 = "#CAB2D6",
  "Xenobiotic_Degradation"         = "#8DA0CB",
  "Other"                          = "#D9D9D9"
)

############################################################
# CHECK MISSING COLORS
############################################################
missing_cols <- setdiff(
  unique(plot_df$Category),
  names(cols)
)

print(missing_cols)

############################################################
# 12️⃣ PLOT
############################################################
p <- ggplot(
  plot_df,
  aes(
    x = Plant_type,
    y = RelAbundance,
    fill = Category
  )
) +
  geom_bar(
    stat = "identity",
    width = 0.75
  ) +
  scale_fill_manual(values = cols) +
  scale_y_continuous(expand = c(0,0)) +
  theme_classic(base_size = 14) +
  theme(
    axis.text.x = element_text(
      face = "bold",
      angle = 45,
      hjust = 1
    ),
    axis.text.y = element_text(face = "bold"),
    axis.title = element_text(face = "bold"),
    legend.title = element_blank(),
    legend.text = element_text(size = 9)
  ) +
  labs(
    title = paste(""
    ),
    x = "Plant Type",
    y = "Relative abundance (%)"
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
      "Functional_Ecology_",
      ECOSYSTEM,
      ".csv"
    )
  ),
  row.names = FALSE
)

ggsave(
  file.path(
    out_path,
    paste0(
      "Functional_Ecology_",
      ECOSYSTEM,
      ".png"
    )
  ),
  p,
  width = 11,
  height = 7,
  dpi = 1200
)

ggsave(
  file.path(
    out_path,
    paste0(
      "Functional_Ecology_",
      ECOSYSTEM,
      ".pdf"
    )
  ),
  p,
  width = 11,
  height = 7
)

############################################################
# DONE
############################################################