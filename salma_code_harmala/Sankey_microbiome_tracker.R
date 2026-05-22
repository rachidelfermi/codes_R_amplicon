############################################################
# HARMALA SANKEY (FINAL – VISUAL RICH + ASV STATS)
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
year  <- "First year"
TOP_N <- 100

############################################################
# PATH
############################################################
base_path <-  "/home/bio/Genomics/dada2_github/salma_harmala/dada2"
setwd(base_path)

ps <- readRDS("phyloseq_harmala.rds")

snapath <- file.path(base_path, "..", "result_and_plot", "sankey_final")
dir_create(snapath)

############################################################
# CLEAN METADATA
############################################################
meta <- data.frame(sample_data(ps))
meta$Year <- trimws(meta$Year)
meta$Compartment <- trimws(meta$Compartment)
meta <- meta[meta$Compartment != "Seeds", ]
meta$Year <- gsub("Second year", "Second year", meta$Year)
sample_data(ps) <- meta

############################################################
# FILTER
############################################################
ps <- prune_samples(sample_sums(ps) > 500, ps)
ps <- prune_taxa(taxa_sums(ps) > 10, ps)

############################################################
# SUBSET YEAR
############################################################
ps_sub <- subset_samples(ps, Year == year)

############################################################
# BUILD DATA
############################################################
df <- psmelt(ps_sub)

df <- df %>%
  group_by(OTU, Compartment) %>%
  summarise(Abundance = sum(Abundance), .groups = "drop") %>%
  pivot_wider(
    names_from  = Compartment,
    values_from = Abundance,
    values_fill = 0
  )

############################################################
# ADD TAXONOMY (KEEP UNASSIGNED FOR STATS)
############################################################
tax <- as.data.frame(tax_table(ps))
tax$OTU <- rownames(tax)

df <- df %>%
  left_join(tax, by = "OTU") %>%
  mutate(
    Taxon = case_when(
      is.na(Genus) ~ "unassigned",
      Genus == "" ~ "unassigned",
      Genus == "Unassigned" ~ "unassigned",
      TRUE ~ Genus
    )
  )

############################################################
# TOTAL
############################################################
df$Total <- df$Soil + df$Roots + df$Shoots

############################################################
# ---- DATA FOR SANKEY (REMOVE UNASSIGNED ONLY HERE)
############################################################
df_plot <- df %>% filter(Taxon != "unassigned")

############################################################
# SELECT TOP TAXA
############################################################
top_taxa <- df_plot %>%
  arrange(desc(Total)) %>%
  slice(1:TOP_N) %>%
  pull(Taxon)

df_plot <- df_plot %>% filter(Taxon %in% top_taxa)

############################################################
# DEFINE STATES + ORIGIN (ASV LEVEL 🔥 KEEP THIS)
############################################################
df_plot <- df_plot %>%
  mutate(
    Roots_state = ifelse(Roots > 0, "Roots", "Lost_Roots"),
    origin = case_when(
      Roots > 0 & Shoots > 0 ~ "Root_transmitted",
      Roots == 0 & Shoots > 0 ~ "Recruited",
      TRUE ~ NA_character_
    )
  )

############################################################
# BUILD LINKS (ASV-LEVEL = RICH VISUAL)
############################################################

links1 <- df_plot %>%
  group_by(Roots_state) %>%
  summarise(value = n(), .groups = "drop") %>%
  mutate(source = "Soil", target = Roots_state, group = "soil_flow")

links2 <- df_plot %>%
  filter(Roots > 0 & Shoots > 0) %>%
  summarise(value = n(), .groups = "drop") %>%
  mutate(source = "Roots", target = "Shoots", group = "root_to_shoot")

links3 <- df_plot %>%
  filter(Roots == 0 & Shoots > 0) %>%
  summarise(value = n(), .groups = "drop") %>%
  mutate(source = "Lost_Roots", target = "Shoots", group = "recruitment")

links4 <- df_plot %>%
  filter(Shoots > 0) %>%
  group_by(Taxon, origin) %>%
  summarise(value = n(), .groups = "drop") %>%
  mutate(source = "Shoots", target = Taxon, group = origin)

links <- bind_rows(links1, links2, links3, links4)

############################################################
# NODES
############################################################
nodes <- data.frame(name = unique(c(links$source, links$target)))
nodes$ID <- 0:(nrow(nodes)-1)

links <- links %>%
  left_join(nodes, by = c("source" = "name")) %>%
  rename(source_id = ID) %>%
  left_join(nodes, by = c("target" = "name")) %>%
  rename(target_id = ID)

############################################################
# COLORS
############################################################
ColourScal <- '
d3.scaleOrdinal()
  .domain(["soil_flow","root_to_shoot","recruitment",
           "Root_transmitted","Recruited"])
  .range(["#AF1C00","#0072B2","#984EA3",
          "#0072B2","#984EA3"])
'

############################################################
# PLOT
############################################################
p <- sankeyNetwork(
  Links = links,
  Nodes = nodes,
  Source = "source_id",
  Target = "target_id",
  Value  = "value",
  NodeID = "name",
  LinkGroup = "group",
  sinksRight = FALSE,
  colourScale = ColourScal,
  fontSize = 16,
  nodeWidth = 25
)

p <- htmlwidgets::onRender(p, '
function(el) {
  var colors = {
    "Soil": "#AF1C00",
    "Roots": "#0072B2",
    "Shoots": "#009E73",
    "Lost_Roots": "#984EA3"
  };

  d3.select(el).selectAll(".node rect")
    .style("fill", function(d) {
      return colors[d.name] || "#CCCCCC";
    });

  d3.select(el).selectAll(".node text")
    .style("font-weight", "bold")
    .style("font-size", "16px");
}
')
p
############################################################
# SAVE
############################################################
html_file <- file.path(
  snapath,
  paste0("Sankey_", gsub(" ", "_", year), ".html")
)

saveNetwork(p, html_file)

webshot2::webshot(html_file,
                  file.path(snapath, paste0("Sankey_", year, ".png")),
                  vwidth = 1400, vheight = 900)

############################################################
# 🔥 ASV TABLE (YOUR REQUEST)
############################################################
asv_table_out <- df %>%
  mutate(
    asvid = OTU,
    role = case_when(
      Roots > 0 & Shoots > 0 ~ "transmitted",
      Roots == 0 & Shoots > 0 ~ "recruited",
      TRUE ~ "other"
    )
  ) %>%
  dplyr::select(asvid, Taxon, Soil, Roots, Shoots, role) %>%
  arrange(desc(Shoots))

write.csv(
  asv_table_out,
  file.path(snapath, paste0("ASV_table_with_role_", year, ".csv")),
  row.names = FALSE
)

############################################################
# 🔥 STATS
############################################################
stats_flow <- asv_table_out %>%
  group_by(role) %>%
  summarise(
    n_asv = n(),
    total_abundance = sum(Shoots)
  )

write.csv(
  stats_flow,
  file.path(snapath, paste0("origin_stats_", year, ".csv")),
  row.names = FALSE
)

############################################################
message("DONE → Rich Sankey + ASV stats complete")

