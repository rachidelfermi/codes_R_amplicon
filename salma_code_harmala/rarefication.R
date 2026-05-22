#!/usr/bin/env Rscript

# ===========================
# Rarefaction — Harmala dataset
# Year × Compartment
# ===========================

suppressPackageStartupMessages({
  library(ggplot2)
  library(tidyr)
  library(phyloseq)
  library(writexl)
  library(dplyr)
  library(fs)
  library(vegan)
  library(ggClusterNet)
})

#---------------------- Paths & data ----------------------#
path <- "/home/bio/Genomics/dada2_github/salma_harmala/swisstransfer_f0d44a0f-61e1-4182-8db5-15314020a752/results"
setwd(path)

ps <- readRDS("phyloseq_harmala.rds")

ps <- prune_samples(sample_sums(ps) > 0, ps)

#---------------------- Output ----------------------#
alppath  <- file.path("..", "result_and_plot")
rarepath <- file.path(alppath, "rarefaction/Richness")
dir_create(rarepath)

method <- "Richness"

#---------------------- Clean metadata ----------------------#
md <- as.data.frame(sample_data(ps))
colnames(md) <- trimws(colnames(md))
colnames(md) <- gsub("Compartement", "Compartment", colnames(md))

md$Year <- trimws(md$Year)
md$Year <- gsub("Fisrt year", "First year", md$Year)

sample_data(ps) <- md

#---------------------- Rarefaction function ----------------------#
phyRare <- function(ps, N) {
  otb  <- as.data.frame(t(ggClusterNet::vegan_otu(ps)))
  otb1 <- vegan::rrarefy(t(otb), N)
  phyloseq(
    otu_table(as.matrix(otb1), taxa_are_rows = FALSE),
    sample_data(ps)
  )
}

#---------------------- Depths ----------------------#
start  <- 100
step   <- 1000
maxD   <- max(sample_sums(ps))
depths <- seq(start, maxD, by = step)

#---------------------- Compute rarefaction ----------------------#
result <- list()

for (i in depths) {
  
  psRe <- phyRare(ps, N = i)
  
  count <- as.data.frame(t(ggClusterNet::vegan_otu(psRe)))
  est   <- vegan::estimateR(t(count))
  index <- est[1, ]
  
  tab <- data.frame(
    ID = names(index),
    depth = i,
    richness = as.numeric(index)
  )
  
  result[[length(result) + 1]] <- tab
}

result <- bind_rows(result)

#---------------------- Remove invalid depths ----------------------#
lib_sizes <- sample_sums(ps)

result <- result %>%
  group_by(ID) %>%
  mutate(richness = ifelse(depth > lib_sizes[ID][[1]], NA, richness)) %>%
  ungroup()

#---------------------- Attach metadata ----------------------#
md <- as.data.frame(sample_data(ps))
md$ID <- rownames(md)

result <- left_join(result, md[, c("ID", "Year", "Compartment")], by = "ID") %>%
  filter(!is.na(richness))

#---------------------- Summary ----------------------#
data_means <- result %>%
  group_by(Compartment, Year, depth) %>%
  summarise(
    mean = mean(richness, na.rm = TRUE),
    sd   = sd(richness, na.rm = TRUE),
    .groups = "drop"
  )

#---------------------- Theme ----------------------#
main_theme <- theme_bw(base_size = 12) +
  theme(
    panel.grid = element_blank(),
    legend.title = element_text(face = "bold"),
    axis.title = element_text(face = "bold")
  )

#---------------------- LOOP PER COMPARTMENT ----------------------#
comps <- unique(result$Compartment)

for (comp in comps) {
  
  sub_res  <- result %>% filter(Compartment == comp)
  sub_mean <- data_means %>% filter(Compartment == comp)
  
  # 🔥 AUTO DEPTH SCALING (KEY FIX)
  max_depth <- quantile(sub_res$depth, 0.95, na.rm = TRUE)
  
  #------------------ 1️⃣ Per sample ------------------#
  p1 <- ggplot(sub_res,
               aes(x = depth, y = richness,
                   group = ID, color = Year)) +
    geom_line(alpha = 0.6) +
    scale_x_continuous(limits = c(0, max_depth)) +
    labs(title = paste("Rarefaction curves —", comp),
         x = "Sequencing depth",
         y = "Richness") +
    main_theme
  
  ggsave(file.path(rarepath,
                   paste0("rare_samples_", comp, ".pdf")),
         p1, width = 6, height = 5)
  
  #------------------ 2️⃣ Mean ------------------#
  p2 <- ggplot(sub_mean,
               aes(x = depth, y = mean, color = Year)) +
    geom_line(size = 1) +
    scale_x_continuous(limits = c(0, max_depth)) +
    labs(title = paste("Rarefaction mean —", comp),
         x = "Sequencing depth",
         y = "Richness (mean)") +
    main_theme
  
  ggsave(file.path(rarepath,
                   paste0("rare_mean_", comp, ".pdf")),
         p2, width = 6, height = 5)
  
  #------------------ 3️⃣ Mean ± SD ------------------#
  p3 <- ggplot(sub_mean,
               aes(x = depth, y = mean,
                   color = Year, fill = Year)) +
    geom_ribbon(aes(ymin = pmax(mean - sd, 0),
                    ymax = mean + sd),
                alpha = 0.25, color = NA) +
    geom_line(size = 1) +
    scale_x_continuous(limits = c(0, max_depth)) +
    labs(title = paste("Rarefaction mean ± SD —", comp),
         x = "Sequencing depth",
         y = "Richness (mean ± SD)") +
    main_theme
  
  ggsave(file.path(rarepath,
                   paste0("rare_sd_", comp, ".pdf")),
         p3, width = 6, height = 5)
  
  print(p1)
  print(p2)
  print(p3)
}

#---------------------- Save data ----------------------#
write.csv(result,
          file.path(rarepath, "harmala_rarefaction_full_data.csv"),
          row.names = FALSE)

cat("✅ DONE — 12 plots generated (4 compartments × 3 types)\n")