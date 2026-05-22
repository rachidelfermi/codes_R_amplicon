#!/usr/bin/env Rscript

suppressPackageStartupMessages({
  library(tidyverse)
  library(phyloseq)
  library(ALDEx2)
  library(ComplexHeatmap)
  library(circlize)
  library(grid)
  library(pheatmap)
  library(Cairo)
})

# ------------------------------------------------------
# 0. USER PATHS
# ------------------------------------------------------
meta_base <- "/srv/lustre01/project/neurdiseas-0rgeriiuji8/users/rachid.elfermi/microbiome/ampliseq_results/meta_analysis"
setwd(meta_base)

ps1 <- readRDS("physeq_obj_PRK.rds")
path_rds <- file.path(meta_base, "picrust", "PATH_picrust_merged.rds")

out_dir <- file.path(meta_base, "results_and_plot", "functional_analysis")
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)


# ------------------------------------------------------
# 1. Subset GUT ONLY
# ------------------------------------------------------
ps <- subset_samples(ps1, Origin == "Gut")

ps <- prune_samples(sample_sums(ps) > 0, ps)

md <- as(sample_data(ps), "data.frame")
md$SampleID <- rownames(md)
unique(md$Country)

# ------------------------------------------------------
# 2. Load PICRUSt2 pathways
# ------------------------------------------------------
pth <- readRDS(path_rds)

sample_cols <- intersect(colnames(pth), md$SampleID)

pth2 <- pth %>%
  select(pathway, description, all_of(sample_cols))

path_desc <- pth2$description
names(path_desc) <- pth2$pathway


# ------------------------------------------------------
# 3. Convert PICRUSt2 table to numeric matrix X
# ------------------------------------------------------
pth_num <- pth2
for (s in sample_cols) pth_num[[s]] <- as.numeric(pth_num[[s]])

X <- data.matrix(pth_num[, sample_cols])
rownames(X) <- pth_num$pathway
X[is.na(X)] <- 0


# ------------------------------------------------------
# 4. CLEAN Condition and RECODE
# ------------------------------------------------------
md$Condition <- trimws(md$Condition)
md$Condition <- tolower(md$Condition)
md$Condition <- recode(
  md$Condition,
  "control"="Control",
  "pd"="PD",
  "parkinson"="PD"
)

stopifnot(all(md$Condition %in% c("Control", "PD")))


# ------------------------------------------------------
# 5. ALIGN metadata EXACTLY ONCE (VERY IMPORTANT)
# ------------------------------------------------------
md <- md[match(colnames(X), md$SampleID), ]
stopifnot(all(md$SampleID == colnames(X)))

conds <- md$Condition
names(conds) <- colnames(X)
stopifnot(identical(names(conds), colnames(X)))

cat("\n✓ Metadata successfully aligned with X\n")


# ------------------------------------------------------
# 6. Remove zero pathways (normal)
# ------------------------------------------------------
X <- X[rowSums(X) > 0, ]
path_desc <- path_desc[rownames(X)]


# ------------------------------------------------------
# 7. RUN ALDEx2 (CORRECT & STABLE)
# ------------------------------------------------------
X_round <- round(X)

aldex_clr <- aldex.clr(X_round, conds, mc.samples = 128, verbose = FALSE)
aldex_t   <- aldex.ttest(aldex_clr)
aldex_e   <- aldex.effect(aldex_clr)

res <- aldex_t %>%
  rownames_to_column("pathway_id") %>%
  left_join(aldex_e %>% rownames_to_column("pathway_id"), by="pathway_id") %>%
  mutate(
    description = path_desc[pathway_id],
    p_adj = we.eBH,          # ✔ correct ALDEx2 Welch FDR
    effect = effect
  ) %>%
  arrange(p_adj)

write_csv(res, file.path(out_dir, "ALDEx2_paths_PD_vs_Control_full.csv"))

cat("✓ ALDEx2 completed\n")
cat("Top 3 results:\n"); print(head(res,3))


# ------------------------------------------------------
# 8. ComplexHeatmap — Z-SCORE matrix
# ------------------------------------------------------
N <- min(50, nrow(res))
top_ids <- res$pathway_id[1:N]

X_top <- X[top_ids, , drop=FALSE]
cs <- colSums(X_top); cs[cs==0] <- 1
relA <- sweep(X_top, 2, cs, "/")

row_labels <- paste0(path_desc[rownames(relA)], " [", rownames(relA), "]")
rownames(relA) <- row_labels

mat_scaled <- t(scale(t(relA)))
mat_scaled[is.na(mat_scaled)] <- 0

# ORDER SAMPLES FOR HEATMAP (do NOT reorder md)
ordered_samples <- md$SampleID[order(md$Condition)]
mat_scaled <- mat_scaled[, ordered_samples]

ha <- HeatmapAnnotation(
  Condition = md$Condition[order(md$Condition)],
  col = list(Condition=c(Control="#1f78b4", PD="#e31a1c"))
)

col_fun <- colorRamp2(
  c(min(mat_scaled), 0, max(mat_scaled)),
  c("blue", "white", "red")
)

# ht <- Heatmap(
#   mat_scaled,
#   name="Z-score",
#   col=col_fun,
#   top_annotation=ha,
#   cluster_rows=TRUE,
#   show_column_dend=FALSE,
#   row_dend_side="left",
#   row_names_side="right",
#   border=FALSE,
#   row_names_gp=gpar(fontsize=7)
# )

# pdf(file.path(out_dir, "heatmap_PD_vs_Control.pdf"), width=14, height=10)
# draw(ht)
# dev.off()

# CairoJPEG(file.path(out_dir, "heatmap_PD_vs_Control.jpg"), width=14, height=10, units="in", res=300)
# draw(ht)
# dev.off()

# cat("✓ ComplexHeatmap saved\n")


# ------------------------------------------------------
# 9. pheatmap (STYLE #2)
# ------------------------------------------------------
pathway_table <- data.frame(
  feature=res$pathway_id,
  description=res$description,
  Level_123=paste0(res$description, " [", res$pathway_id, "]"),
  p_adj=res$p_adj,
  Effect=res$effect
)
rownames(pathway_table) <- pathway_table$feature

top_ids <- res$pathway_id[1:N]

kegg_abundance3 <- X[top_ids, , drop=FALSE]
col_sums <- colSums(kegg_abundance3)
relative_abundance <- t(t(kegg_abundance3) / col_sums)

table <- merge(pathway_table, relative_abundance,
               by.x="feature", by.y="row.names")
rownames(table) <- table$Level_123

annotation_row <- table[, c("p_adj","Effect"), drop=FALSE]
rownames(annotation_row) <- rownames(table)

# order row annotation by Effect
annotation_row <- annotation_row[order(annotation_row$Effect), , drop=FALSE]

# column annotation = md (NO REORDER)
annotation_col <- data.frame(Condition = md$Condition)
rownames(annotation_col) <- md$SampleID

ann_colors <- list(
  p_adj=colorRampPalette(c("white","green"))(100),
  Effect=colorRampPalette(c("red","white","blue"))(100),
  Condition=c("Control"="#1f78b4","PD"="#e31a1c")
)

df <- as.matrix(table[, colnames(relative_abundance)])

# reorder df columns == md order (correct!)
df <- df[, md$SampleID, drop=FALSE]

# reorder rows like annotation_row
df <- df[rownames(annotation_row), , drop=FALSE]

df <- df[apply(df, 1, function(x) sd(x, na.rm=TRUE) > 0), ]

wrap_fun <- function(x, width=45){
  sapply(x, function(xx) paste(strwrap(xx, width), collapse="\n"))
}
rownames(df) <- wrap_fun(rownames(df),45)

ordered_samples <- md$SampleID[order(md$Condition)]

df <- df[, ordered_samples, drop=FALSE]
annotation_col <- annotation_col[ordered_samples, , drop=FALSE]

# ----------------------
# DRAW HEATMAP (PDF)
# ----------------------
pdf(file.path(out_dir, "PICRUSt2_pheatmap_PD_vs_Control.pdf"), width=15, height=18)

pheatmap(df,
  color=colorRampPalette(c("blue","white","red"))(100),
  annotation_col=annotation_col,
  annotation_row=annotation_row,
  annotation_colors=ann_colors,
  scale="row",
  cluster_rows=FALSE,
  cluster_cols=FALSE,

  show_colnames=FALSE,      # ← hide sample names
  show_rownames=TRUE,
  fontsize_row=7,
  fontsize_col=7,
  border_color=NA
)

dev.off()

# ----------------------
# DRAW HEATMAP (JPG)
# ----------------------
jpeg(file.path(out_dir, "PICRUSt2_pheatmap_PD_vs_Control.jpg"),
     width=3500, height=4500, res=300, type="cairo")

pheatmap(df,
  color=colorRampPalette(c("blue","white","red"))(100),
  annotation_col=annotation_col,
  annotation_row=annotation_row,
  annotation_colors=ann_colors,
  scale="row",
  cluster_rows=FALSE,
  cluster_cols=FALSE,

  show_colnames=FALSE,
  show_rownames=TRUE,
  fontsize_row=7,
  fontsize_col=7,
  border_color=NA
)

dev.off()

cat("✓ pheatmap saved correctly\n")
# ------------------------------------------------------
# 10. BARPLOT (Effect Size) — PD ON TOP, CONTROL BELOW
# ------------------------------------------------------
# PD-enriched (effect > 0)
disp_pd <- res %>%
  filter(effect > 0) %>%
  slice_max(effect, n = 20) %>%         # top 20 upregulated
  mutate(
    name = paste0(description, " [", pathway_id, "]"),
    Direction = "Higher in PD"
  ) %>%
  arrange(effect)                       # internal ordering

# Control-enriched (effect < 0)
disp_ctrl <- res %>%
  filter(effect < 0) %>%
  slice_min(effect, n = 20) %>%         # top 20 downregulated
  mutate(
    name = paste0(description, " [", pathway_id, "]"),
    Direction = "Higher in Control"
  ) %>%
  arrange(effect)

# Bind in order: Control block at bottom, PD block at top
disp2 <- bind_rows(
  disp_ctrl,   # bottom section → blue
  disp_pd      # top section → red
)

# Factor to preserve order
disp2$name <- factor(disp2$name, levels = disp2$name)

# Plot
p_bar2 <- ggplot(disp2, aes(x = effect, y = name, fill = Direction)) +
  geom_col() +
  theme_bw() +
  scale_fill_manual(values = c(
    "Higher in PD" = "red",
    "Higher in Control" = "blue"
  )) +
  labs(x = "Effect Size (ALDEx2)", y = NULL) +
  theme(
    axis.text.y = element_text(size = 6)
  )

ggsave(file.path(out_dir, "barplot_effect_size_GROUPED.pdf"),
       p_bar2, width = 10, height = 8)

ggsave(file.path(out_dir, "barplot_effect_size_GROUPED.jpg"),
       p_bar2, width = 10, height = 8, dpi = 300)


# ------------------------------------------------------
# 11. VOLCANO PLOT — PD red, Control blue
# ------------------------------------------------------

volcano_df <- res %>%
  mutate(
    neglog10 = -log10(p_adj + 1e-16),
    Direction = ifelse(effect > 0, "Higher in PD", "Higher in Control")
  )

top_labs <- volcano_df %>%
  slice_min(p_adj, n = 12) %>%
  pull(pathway_id)

p_volcano <- ggplot(volcano_df, aes(effect, neglog10, color = Direction)) +
  geom_point(alpha = 0.8) +
  geom_vline(xintercept = 0, linetype = 2) +
  geom_text_repel(
    data = subset(volcano_df, pathway_id %in% top_labs),
    aes(label = description),
    size = 3,
    max.overlaps = 20
  ) +
  scale_color_manual(values = c(
    "Higher in PD" = "red",
    "Higher in Control" = "blue"
  )) +
  theme_bw() +
  labs(x = "Effect Size (ALDEx2)", y = "-log10(FDR)")

ggsave(file.path(out_dir, "volcano_plot.pdf"), p_volcano, width = 10, height = 7)
ggsave(file.path(out_dir, "volcano_plot.jpg"), p_volcano, width = 10, height = 7, dpi = 300)

# ------------------------------------------------------
# 12. DOT PLOT — Top 20 Significant Pathways
# ------------------------------------------------------
sig20 <- res %>%
  filter(p_adj < 0.05) %>%
  slice_head(n = 50) %>%
  mutate(
    Direction = ifelse(effect > 0, "Higher in PD", "Higher in Control"),
    label = paste0(description, " [", pathway_id, "]")
  )

p_dot <- ggplot(sig20, aes(effect, reorder(label, effect),
                           color = Direction, size = -log10(p_adj))) +
  geom_point() +
  theme_bw() +
  scale_color_manual(values = c(
    "Higher in PD" = "red",
    "Higher in Control" = "blue"
  )) +
  labs(x = "Effect Size", y = NULL, size = "-log10(FDR)")

ggsave(file.path(out_dir, "dotplot_top20.pdf"), p_dot, width = 10, height = 8)
ggsave(file.path(out_dir, "dotplot_top20.jpg"), p_dot, width = 10, height = 8, dpi = 300)

