setwd("~/HW3")

# Pasikraunu paketus
library(data.table)
library(tidyverse)
library(ggplot2)
library(rtracklayer)
library(GenomicRanges)
library(EnrichedHeatmap)

########### the distribution of VST expression values per sample ###########
# Įkeliu VST ekspresijos duomenis
# Separatorius = tarpas, pirmas stulpelis = gene ID
vst <- read.table(
  "data/VST_data.csv",
  header = TRUE,
  sep = " ",
  row.names = 1,
  check.names = FALSE
)

# Patikrinu dimensijas
cat("Matrix dimensions:", dim(vst)[1], "genes x", dim(vst)[2], "samples\n")
cat("Sample names:\n")
print(colnames(vst))
cat("\nFirst few values:\n")
print(vst[1:3, 1:4])


# Create one boxplot or violin plot showing the distribution of VST expression values per sample

# Mėginių grupės (pirmi 10 = normal, paskutiniai 10 = tumor)
sample_groups <- data.frame(
  sample = colnames(vst),
  group = c(rep("Normal", 10), rep("Tumor", 10))
)

# Pertvarkyti į "long" formatą boxplot'ui
vst_long <- as.data.frame(vst) %>%
  rownames_to_column("gene") %>%
  pivot_longer(
    cols = -gene,
    names_to = "sample",
    values_to = "vst_value"
  ) %>%
  left_join(sample_groups, by = "sample")

# Išlaikyti mėginių tvarką (normal pirma, tumor po to)
vst_long$sample <- factor(vst_long$sample, levels = colnames(vst))

png("plots/vst_boxplot_per_sample.png", width = 1400, height = 700)

ggplot(vst_long, aes(x = sample, y = vst_value, fill = group)) +
  geom_boxplot(outlier.size = 0.3, alpha = 0.8) +
  scale_fill_manual(values = c("Normal" = "#4DBBD5", "Tumor" = "#E64B35")) +
  theme_bw() +
  theme(
    axis.text.x = element_text(angle = 45, hjust = 1, size = 11),
    axis.text.y = element_text(size = 11),
    axis.title = element_text(size = 14, face = "bold"),
    plot.title = element_text(size = 16, face = "bold"),
    legend.title = element_text(size = 13, face = "bold"),
    legend.text = element_text(size = 12)
  ) +
  labs(
    title = "VST Expression Distribution per Sample",
    x = "Sample",
    y = "VST expression value",
    fill = "Group"
  )

dev.off()



########### the distribution of beta values per sample ###########
# Methylation failai ir grupės
meth_files <- c(
  "data/GSM4505857_N2_CpG_methylation.bed.gz",
  "data/GSM4505863_N12_CpG_methylation.bed.gz",
  "data/GSM4505867_T2_CpG_methylation.bed.gz",
  "data/GSM4505873_T12_CpG_methylation.bed.gz"
)

meth_labels <- c("N2 (Normal)", "N12 (Normal)", "T2 (Tumor)", "T12 (Tumor)")
meth_groups <- c("Normal", "Normal", "Tumor", "Tumor")

# Įkrauti TIK chr1 iš kiekvieno failo (greičiau)
meth_list <- list()

for (i in seq_along(meth_files)) {
  cat("Loading", meth_labels[i], "...\n")
  
  # Įkrauti visą failą su data.table (greitas)
  dt <- fread(meth_files[i], header = TRUE)
  
  # Filtruoti tik chr1
  setnames(dt, c("chr", "start", "end", "meth"))
  dt_chr1 <- dt[chr == "chr1"]
  
  meth_list[[i]] <- data.frame(
    sample = meth_labels[i],
    group = meth_groups[i],
    beta = dt_chr1$meth / 100   # konvertuoti % -> beta (0-1)
  )
  
  rm(dt, dt_chr1); gc()
}

meth_long <- rbindlist(meth_list)
cat("\nTotal CpGs (chr1):", nrow(meth_long), "\n")


# Išlaikyti mėginių tvarką
meth_long$sample <- factor(meth_long$sample, 
                            levels = c("N2 (Normal)", "N12 (Normal)", 
                                       "T2 (Tumor)", "T12 (Tumor)"))

png("plots/methylation_boxplot_per_sample.png", width = 900, height = 700)

ggplot(meth_long, aes(x = sample, y = beta, fill = group)) +
  geom_boxplot(outlier.size = 0.2, alpha = 0.8) +
  scale_fill_manual(values = c("Normal" = "#4DBBD5", "Tumor" = "#E64B35")) +
  theme_bw() +
  theme(
    axis.text.x = element_text(angle = 30, hjust = 1, size = 12),
    axis.text.y = element_text(size = 12),
    axis.title = element_text(size = 14, face = "bold"),
    plot.title = element_text(size = 16, face = "bold"),
    legend.title = element_text(size = 13, face = "bold"),
    legend.text = element_text(size = 12)
  ) +
  labs(
    title = "Methylation (beta) Distribution per Sample (chr1)",
    x = "Sample",
    y = "Methylation beta value",
    fill = "Group"
  )

dev.off()
