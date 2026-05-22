############################################################
# SAMUEL SANKEY
# BULK SOIL DIRECT → TAXON
############################################################

suppressPackageStartupMessages({
  library(phyloseq)
  library(tidyverse)
  library(networkD3)
  library(htmlwidgets)
  library(fs)
  library(webshot2)
})

############################################################
# PARAMETERS
############################################################
SITE <- "Grara"

prev_threshold <- 0.2
TOP_N <- 10

############################################################
# PATH
############################################################
base_path <- "/home/bio/Genomics/dada2_github/bulbul/samuel"

setwd(base_path)

ps <- readRDS("phyloseq_genus_res_merged_SiteRenamed.rds")

snapath <- file.path(
  base_path,
  "result_and_plot",
  "sankey_bulksoil_direct"
)

dir_create(snapath)

############################################################
# FILTER SITE
############################################################
ps <- subset_samples(ps, Ecosystem == SITE)

ps <- prune_samples(sample_sums(ps) > 200, ps)
ps <- prune_taxa(taxa_sums(ps) > 0, ps)
sample_data(ps)$Plant_type
############################################################
# MELT
############################################################
df <- psmelt(ps)

############################################################
# REMOVE BULK SOIL SELF LOOP

############################################################
# TAXONOMY
############################################################
tax <- as.data.frame(tax_table(ps))

tax$OTU <- rownames(tax)

df <- df %>%
  left_join(tax, by = "OTU") %>%
  mutate(
    Taxon = case_when(
      is.na(Genus.y) ~ "unassigned",
      Genus.y == "" ~ "unassigned",
      TRUE ~ Genus.y
    )
  ) %>%
  filter(Taxon != "unassigned")

############################################################
# PREVALENCE
############################################################
df_prev <- df %>%
  group_by(OTU, Plant_type) %>%
  summarise(
    prevalence = sum(Abundance > 0) /
      n_distinct(Sample),
    total = sum(Abundance),
    .groups = "drop"
  ) %>%
  filter(prevalence >= prev_threshold)

############################################################
# TOP TAXA
############################################################
top_taxa <- df_prev %>%
  group_by(Plant_type) %>%
  arrange(desc(total)) %>%
  slice(1:TOP_N) %>%
  pull(OTU)

df <- df %>%
  filter(OTU %in% top_taxa)

############################################################
# SPLIT DATA
############################################################

# NORMAL PLANTS
df_normal <- df %>%
  filter(Plant_type != "Bulk soil")

# BULK SOIL
df_bulk <- df %>%
  filter(Plant_type == "Bulk soil")

############################################################
# LINKS
############################################################

############################################################
# PLANT → SAMPLE TYPE
############################################################
links1 <- df_normal %>%
  group_by(Plant_type, Sample_type) %>%
  summarise(
    value = sum(Abundance),
    .groups = "drop"
  ) %>%
  mutate(group = Plant_type) %>%
  rename(
    source = Plant_type,
    target = Sample_type
  )

############################################################
# SAMPLE TYPE → TAXON
############################################################
links2 <- df_normal %>%
  group_by(
    Plant_type,
    Sample_type,
    Taxon
  ) %>%
  summarise(
    value = sum(Abundance),
    .groups = "drop"
  ) %>%
  mutate(group = Plant_type) %>%
  rename(
    source = Sample_type,
    target = Taxon
  )

############################################################
# BULK SOIL → TAXON DIRECT
############################################################
links_bulk <- df_bulk %>%
  group_by(
    Plant_type,
    Taxon
  ) %>%
  summarise(
    value = sum(Abundance),
    .groups = "drop"
  ) %>%
  mutate(group = "Bulk soil") %>%
  rename(
    source = Plant_type,
    target = Taxon
  )

############################################################
# FINAL LINKS
############################################################
links <- bind_rows(
  links1,
  links2,
  links_bulk
)

############################################################
# NODES
############################################################
nodes <- data.frame(
  name = unique(
    c(
      links$source,
      links$target
    )
  )
)

nodes$ID <- 0:(nrow(nodes)-1)

############################################################
# MAP IDS
############################################################
links <- links %>%
  left_join(
    nodes,
    by = c("source" = "name")
  ) %>%
  rename(source_id = ID) %>%
  left_join(
    nodes,
    by = c("target" = "name")
  ) %>%
  rename(target_id = ID)

############################################################
# ORDER NODES
############################################################

node_order <- c(
  
  # FIRST LAYER
  "Bulk soil",
  "Shrub",
  "Small vegetation",
  "Tree",
  
  # SECOND LAYER
  "Root",
  "Rhizosphere",
  "Shoot"
)

############################################################
# FORCE ORDER USING MATCH
############################################################

nodes$order <- match(nodes$name, node_order)

# taxa after predefined nodes
nodes$order[is.na(nodes$order)] <- 
  max(nodes$order, na.rm = TRUE) + 
  rank(nodes$name[is.na(nodes$order)])

nodes <- nodes %>%
  arrange(order)

############################################################
# RECREATE IDS
############################################################

nodes$ID <- 0:(nrow(nodes)-1)
############################################################
# REMAP AFTER SORTING
############################################################
links <- links %>%
  select(-source_id, -target_id) %>%
  left_join(
    nodes,
    by = c("source" = "name")
  ) %>%
  rename(source_id = ID) %>%
  left_join(
    nodes,
    by = c("target" = "name")
  ) %>%
  rename(target_id = ID)

############################################################
# COLORS
############################################################
ColourScal <- '
d3.scaleOrdinal()
.domain([
"Tree",
"Shrub",
"Small vegetation",
"Bulk soil"
])
.range([
"#2E8B57",
"#D95F02",
"#7570B3",
"#D53912"
])
'

############################################################
# SANKEY
############################################################

p <- sankeyNetwork(
  Links = links,
  Nodes = nodes,
  Source = "source_id",
  Target = "target_id",
  Value = "value",
  NodeID = "name",
  LinkGroup = "group",
  sinksRight = FALSE,
  nodeWidth = 30,
  nodePadding = 5,
  fontSize = 16,
  width = 2200,
  height = 900,
  colourScale = ColourScal
)
############################################################
# CUSTOM STYLE
############################################################
p <- htmlwidgets::onRender(p, '
function(el) {

  var colorScale = d3.scaleOrdinal()
    .domain([
      "Tree",
      "Shrub",
      "Small vegetation",
      "Bulk soil"
    ])
    .range([
      "#2E8B57",
      "#D95F02",
      "#7570B3",
      "#D53912"
    ]);

  var nodeColors = {

    "Tree": "#2E8B57",
    "Shrub": "#D95F02",
    "Small vegetation": "#7570B3",
    "Bulk soil": "#D53912",

    "Rhizosphere": "#1B9E77",
    "Root": "#1F78B4",
    "Shoot": "#CC79A7"
  };

  ////////////////////////////////////////////////////////////
  // NODE COLORS
  ////////////////////////////////////////////////////////////
  d3.select(el)
    .selectAll(".node rect")
    .style("fill", function(d) {
      return nodeColors[d.name] || "#CCCCCC";
    });

  ////////////////////////////////////////////////////////////
  // LINK COLORS
  ////////////////////////////////////////////////////////////
  d3.select(el)
    .selectAll(".link")
    .style("stroke", function(d) {
      return colorScale(d.group);
    })
    .style("stroke-opacity", 0.5);

  ////////////////////////////////////////////////////////////
  // TEXT STYLE
  ////////////////////////////////////////////////////////////
  d3.select(el)
    .selectAll(".node text")
    .style("font-weight", "bold")
    .style("font-size", "12px")
    .style("font-style", function(d) {

      if (
        d.name == "Tree" ||
        d.name == "Shrub" ||
        d.name == "Small vegetation" ||
        d.name == "Bulk soil" ||
        d.name == "Rhizosphere" ||
        d.name == "Root" ||
        d.name == "Shoot"
      ) {
        return "normal";
      }

      return "italic";
    });
}
')

############################################################
# SHOW
############################################################
p

############################################################
# SAVE
############################################################
html_file <- file.path(
  snapath,
  "Sankey_bulksoil_direct.html"
)

saveNetwork(
  p,
  html_file
)

webshot2::webshot(
  html_file,
  file.path(
    snapath,
    "Sankey_bulksoil_direct.png"
  ),
  vwidth = 1200,
  vheight = 600
)

############################################################
message("DONE")

