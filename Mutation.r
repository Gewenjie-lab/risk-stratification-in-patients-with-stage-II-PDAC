################################################################################
# Genomic Analysis: Somatic Mutation Profiling
################################################################################

# Set working directory
setwd("***")

# Clear all objects from the current R environment
rm(list = ls())

# Install maftools if needed
# BiocManager::install("maftools")

require(maftools)

options(stringsAsFactors = FALSE)

library(data.table)
library(tidyverse)

# Load TCGA-PAAD mutation data downloaded from UCSC Xena
tmp <- fread("TCGA-PAAD.mutect2_snv.tsv.gz")

# Load survival information of 60 Stage II samples
stage2 <- read.table(
  "TCGA-PAAD.stage2.survival.tsv",
  header = TRUE,
  stringsAsFactors = FALSE,
  sep = "\t",
  check.names = FALSE
)

# Rename mutation data columns to MAF-compatible format
colnames(tmp) <- c(
  "Tumor_Sample_Barcode",
  "Hugo_Symbol",
  "Chromosome",
  "Start_Position",
  "End_Position",
  "Reference_Allele",
  "Tumor_Seq_Allele2",
  "HGVSp_Short",
  "effect",
  "Consequence",
  "vaf"
)

# Add required MAF fields
tmp$Entrez_Gene_Id <- 1
tmp$Center <- "ucsc"
tmp$NCBI_Build <- "GRCh38"
tmp$Strand <- "+"
tmp$Variant_Classification <- tmp$effect

# Check mutation classification distribution
tail(sort(table(tmp$Variant_Classification)))

# Define reference allele as Tumor_Seq_Allele1
tmp$Tumor_Seq_Allele1 <- tmp$Reference_Allele

# Define variant type
tmp$Variant_Type <- ifelse(
  tmp$Reference_Allele %in% c("A", "C", "T", "G") &
    tmp$Tumor_Seq_Allele2 %in% c("A", "C", "T", "G"),
  "SNP",
  "INDEL"
)

table(tmp$Variant_Type)

################################################################################
# Extract Stage II Mutation Data
################################################################################

# Merge mutation data with Stage II survival information
# A total of 57 Stage II samples have mutation data
tmp_stage2 <- merge(
  tmp,
  stage2,
  by.x = "Tumor_Sample_Barcode",
  by.y = "sample",
  all.x = FALSE,
  all.y = FALSE
)

table(tmp_stage2$Tumor_Sample_Barcode)

# Extract mutation data for long-term survival samples
tmp_stage2_long <- tmp_stage2[tmp_stage2$surv.state == "long", ]
table(tmp_stage2_long$Tumor_Sample_Barcode)

# Extract mutation data for short-term survival samples
tmp_stage2_short <- tmp_stage2[tmp_stage2$surv.state == "short", ]
table(tmp_stage2_short$Tumor_Sample_Barcode)

# Extract clinical data for long-term survival samples with mutation data
common_samples <- intersect(
  stage2$sample,
  tmp_stage2_long$Tumor_Sample_Barcode
)

stage2_long <- stage2[stage2$sample %in% common_samples, ]

# Extract clinical data for short-term survival samples with mutation data
common_samples1 <- intersect(
  stage2$sample,
  tmp_stage2_short$Tumor_Sample_Barcode
)

stage2_short <- stage2[stage2$sample %in% common_samples1, ]

################################################################################
# Create MAF Objects
################################################################################

# Long-term survival group MAF object
stage2_long$Tumor_Sample_Barcode <- stage2_long$sample

tcga.paad_long <- read.maf(
  maf = tmp_stage2_long,
  clinicalData = stage2_long,
  vc_nonSyn = names(tail(sort(table(tmp_stage2_long$Variant_Classification))))
)

# Short-term survival group MAF object
stage2_short$Tumor_Sample_Barcode <- stage2_short$sample

tcga.paad_short <- read.maf(
  maf = tmp_stage2_short,
  clinicalData = stage2_short,
  vc_nonSyn = names(tail(sort(table(tmp_stage2_short$Variant_Classification))))
)

# Combined Stage II MAF object
stage2_57 <- rbind(stage2_long, stage2_short)
tmp1 <- rbind(tmp_stage2_long, tmp_stage2_short)

tcga.paad <- read.maf(
  maf = tmp1,
  clinicalData = stage2_57,
  vc_nonSyn = names(tail(sort(table(tmp1$Variant_Classification))))
)

################################################################################
# Survival Analysis of Mutation Status
################################################################################

# Load survival information for all TCGA-PAAD samples
all_survival <- read.table(
  "TCGA-PAAD.survival (1).tsv",
  header = TRUE,
  stringsAsFactors = FALSE,
  sep = "\t",
  check.names = FALSE
)

# Merge mutation data with all survival samples
# A total of 177 samples have both mutation and survival data
tmp_a <- merge(
  tmp,
  all_survival,
  by.x = "Tumor_Sample_Barcode",
  by.y = "sample",
  all.x = FALSE,
  all.y = FALSE
)

table(tmp_a$Tumor_Sample_Barcode)

# Extract survival information for samples with mutation data
common_a <- intersect(
  all_survival$sample,
  tmp_a$Tumor_Sample_Barcode
)

sur_a <- all_survival[all_survival$sample %in% common_a, ]

# Convert survival time from days to years
sur_a$OS.time.year <- sur_a$OS.time / 365

# Add MAF-compatible sample barcode column
sur_a$Tumor_Sample_Barcode <- sur_a$sample

# Create all-sample MAF object
tcga.paad_all <- read.maf(
  maf = tmp_a,
  clinicalData = sur_a,
  vc_nonSyn = names(tail(sort(table(tmp_a$Variant_Classification))))
)

# Survival analysis based on mutation status
mafSurvival(
  maf = tcga.paad_all,
  genes = c("COL22A1"),
  time = "OS.time.year",
  Status = "OS",
  isTCGA = FALSE
)

mafSurvival(
  maf = tcga.paad,
  genes = c("COL22A1"),
  time = "OS.time.year",
  Status = "OS",
  isTCGA = FALSE
)

mafSurvival(
  maf = tcga.paad,
  genes = c("KRAS"),
  time = "OS.time.year",
  Status = "OS",
  isTCGA = FALSE
)

mafSurvival(
  maf = tcga.paad,
  genes = c("TP53"),
  time = "OS.time.year",
  Status = "OS",
  isTCGA = FALSE
)

mafSurvival(
  maf = tcga.paad,
  genes = c("SMAD4"),
  time = "OS.time.year",
  Status = "OS",
  isTCGA = FALSE
)

mafSurvival(
  maf = tcga.paad,
  genes = c("CDKN2A"),
  time = "OS.time.year",
  Status = "OS",
  isTCGA = FALSE
)

dev.off()
################################################################################
# Mutation Landscape Visualization
################################################################################

# Overall mutation landscape of 57 Stage II samples
oncoplot(
  maf = tcga.paad,
  top = 20
)

dev.off()

# Define colors for long- and short-survival groups
fabcolors <- c(
  "long" = "#8ed4c8",
  "short" = "#e58cb0"
)

fabcolors <- list(
  surv.state = fabcolors
)

# Define colors for mutation types
mutation_colors <- c(
  "missense_variant" = "#009acd",
  "frameshift_variant" = "#aac870",
  "stop_gained" = "#ad87b0",
  "3_prime_UTR_variant" = "#897dd3",
  "synonymous_variant" = "#dc5d4c",
  "Multi_Hit" = "#67bc8d"
)

library(maftools)

# Plot mutation landscape with survival annotation
oncoplot(
  maf = tcga.paad,
  top = 20,
  colors = mutation_colors,
  clinicalFeatures = "surv.state",
  annotationColor = fabcolors,
  sortByAnnotation = TRUE,
  logColBar = TRUE,
  draw_titv = TRUE
)

dev.off()

# Save MAF object
save(tcga.paad, file = "TCGA.PAAD.mut.rda")

################################################################################
# Mutation Landscape of Selected Genes
################################################################################

# Plot mutation status of selected genes
oncostrip(
  maf = tcga.paad,
  genes = c("CDKN2A", "COL22A1", "TENM3")
)

dev.off()

# Compare mutation landscape between long- and short-survival groups
genes <- c(
  "KRAS", "TP53", "SMAD4", "CDKN2A", "TTN",
  "COL22A1", "RYR1", "APOB", "TENM3"
)

coOncoplot(
  m1 = tcga.paad_long,
  m2 = tcga.paad_short,
  m1Name = "long",
  m2Name = "short",
  genes = genes
)

# Bar plot comparing mutation frequencies between groups
coBarplot(
  m1 = tcga.paad_long,
  m2 = tcga.paad_short,
  m1Name = "long",
  m2Name = "short",
  genes = genes,
  col = mutation_colors
)

dev.off()

################################################################################
# Lollipop Plot of COL22A1 Mutations
################################################################################

lollipopPlot(
  maf = tcga.paad,
  gene = "COL22A1",
  AACol = "HGVSp_Short",
  showMutationRate = TRUE,
  labelPos = c(161, 674, 1288)
)

dev.off()

################################################################################
# Variant Allele Frequency-Based Clonal Heterogeneity
################################################################################

vafclust <- inferHeterogeneity(
  maf = tcga.paad_long,
  tsb = "TCGA-FB-A545-01A",
  vafCol = "vaf"
)

plotClusters(clusters = vafclust)

################################################################################
# Tumor Mutation Burden Calculation
################################################################################

short.tmb <- tmb(
  tcga.paad_short,
  captureSize = 38,
  logScale = TRUE
)

short.tmb$group <- "short"

long.tmb <- tmb(
  tcga.paad_long,
  captureSize = 38,
  logScale = TRUE
)

long.tmb$group <- "long"

tmb <- rbind(short.tmb, long.tmb)

write.csv(tmb, "TMB.csv", row.names = FALSE)
################################################################################
# Comparison of TMB and MATH Between Long- and Short-Survival Groups
################################################################################

library(ggplot2)
library(ggpubr)

################################################################################
# TMB Boxplot with Wilcoxon Rank-Sum Test
################################################################################

ggplot(tmb, aes(x = group, y = total_perMB, fill = group)) +
  geom_boxplot(width = 0.6) +
  scale_fill_manual(values = c("long" = "#2fa1dd", "short" = "#f87669")) +
  stat_compare_means(
    method = "wilcox.test",
    label = "p.signif"
  ) +
  labs(title = "TMB") +
  theme_minimal() +
  theme(
    plot.title = element_text(hjust = 0.5),
    panel.grid = element_blank(),
    panel.border = element_rect(color = "black", fill = NA, size = 0.5),
    axis.title.x = element_blank(),
    axis.title.y = element_blank(),
    legend.position = "none"
  )

dev.off()

################################################################################
# TMB Bar Plot with Mean ± SE and Wilcoxon Test
################################################################################

ggplot(tmb, aes(x = group, y = total_perMB, fill = group)) +
  geom_bar(
    stat = "summary",
    fun = mean,
    width = 0.5,
    alpha = 0.8
  ) +
  stat_summary(
    geom = "errorbar",
    fun.data = mean_se,
    width = 0.2,
    color = "black",
    linewidth = 0.8
  ) +
  geom_point(
    position = position_jitterdodge(
      jitter.width = 0.15,
      jitter.height = 0,
      dodge.width = 0.6
    ),
    size = 1.5,
    alpha = 0.7,
    color = "black"
  ) +
  stat_compare_means(
    method = "wilcox.test",
    label = "p.signif",
    comparisons = list(c("long", "short")),
    label.y = max(tmb$total_perMB, na.rm = TRUE) * 1.05
  ) +
  scale_fill_manual(values = c("long" = "#99CCFF", "short" = "#FF9999")) +
  labs(title = "TMB") +
  theme_classic() +
  theme(
    plot.title = element_text(hjust = 0.5, face = "bold", size = 14),
    panel.border = element_rect(color = "black", fill = NA, linewidth = 1),
    axis.text = element_text(color = "black", size = 12),
    axis.ticks.length = unit(0.3, "cm"),
    axis.title = element_blank(),
    legend.position = "none"
  )

################################################################################
# MATH Score Bar Plot with Mean ± SE and Wilcoxon Test
################################################################################

library(openxlsx)

# Load MATH score table
MATH <- read.xlsx("MATH.xlsx", sheet = 1)

ggplot(MATH, aes(x = group, y = MATH, fill = group)) +
  geom_bar(
    stat = "summary",
    fun = mean,
    width = 0.5,
    alpha = 0.8
  ) +
  stat_summary(
    geom = "errorbar",
    fun.data = mean_se,
    width = 0.2,
    color = "black",
    linewidth = 0.8
  ) +
  geom_point(
    position = position_jitterdodge(
      jitter.width = 0.15,
      jitter.height = 0,
      dodge.width = 0.6
    ),
    size = 1.5,
    alpha = 0.7,
    color = "black"
  ) +
  stat_compare_means(
    method = "wilcox.test",
    label = "p.signif",
    comparisons = list(c("long", "short")),
    label.y = max(MATH$MATH, na.rm = TRUE) * 1.05
  ) +
  scale_fill_manual(values = c("long" = "#99CCFF", "short" = "#FF9999")) +
  labs(title = "MATH") +
  theme_classic() +
  theme(
    plot.title = element_text(hjust = 0.5, face = "bold", size = 14),
    panel.border = element_rect(color = "black", fill = NA, linewidth = 1),
    axis.text = element_text(color = "black", size = 12),
    axis.ticks.length = unit(0.3, "cm"),
    axis.title = element_blank(),
    legend.position = "none"
  )

dev.off()
################################################################################
# COL22A1 Mutation-Associated Pathway Enrichment Visualization
################################################################################

setwd("***")

################################################################################
# Stage II Cohort
################################################################################

# Load enrichment result of COL22A1-mutant vs wild-type samples
a <- read.csv(
  "COL22A1_MUT_WT_stage2.csv",
  header = TRUE,
  check.names = FALSE
)

library(ggplot2)
library(dplyr)

# Sort pathways by normalized enrichment score and visualize results
p <- a %>%
  arrange(`Normalized Enriched Score`) %>%
  mutate(
    Description = factor(Description, levels = unique(Description))
  ) %>%
  ggplot(
    aes(
      x = `Normalized Enriched Score`,
      y = Description
    )
  ) +
  geom_col(
    aes(fill = count),
    alpha = 0.7,
    width = 0.7,
    position = position_dodge(width = 0.7)
  ) +
  geom_text(
    aes(x = 0.1, label = Description),
    hjust = 0,
    fontface = "plain",
    size = 6
  ) +
  scale_x_continuous(expand = c(0, 0)) +
  scale_fill_gradient(
    name = "count",
    low = "#99CCFF",
    high = "#FF9999"
  ) +
  theme_classic() +
  theme(
    axis.text.y.left = element_blank(),
    axis.ticks.y = element_blank(),
    text = element_text(size = 12),
    axis.text.x = element_text(
      colour = "black",
      size = 12
    ),
    axis.text.y = element_text(
      colour = "black",
      size = 12
    )
  )

p

# Save plot as PDF
ggsave(
  "COL22A1_stageII_enrichment.pdf",
  plot = p,
  width = 4.5,
  height = 5
)

################################################################################
# All-Stage Cohort
################################################################################

# Load enrichment result of COL22A1-mutant vs wild-type samples
a <- read.csv(
  "COL22A1_MUT_WT_allsample.csv",
  header = TRUE,
  check.names = FALSE
)

library(dplyr)
library(tibble)
library(ggplot2)

# Get pathway categories
cates <- unique(a$category)

# Number of empty bars inserted between categories
empty_bar <- 1

# Prepare plotting data
data <- a %>%
  ungroup() %>%
  dplyr::select(
    category,
    Description,
    `Normalized Enriched Score`,
    count
  ) %>%
  add_row(
    tibble(
      category = rep(cates, empty_bar),
      Description = rep(cates, empty_bar),
      `Normalized Enriched Score` = NA,
      count = NA
    )
  ) %>%
  mutate(
    category = factor(category, levels = cates)
  ) %>%
  arrange(
    category,
    is.na(`Normalized Enriched Score`),
    desc(`Normalized Enriched Score`)
  ) %>%
  tibble::rowid_to_column("id") %>%
  mutate(
    size = ifelse(is.na(`Normalized Enriched Score`), 4, 3),
    padding = ifelse(is.na(`Normalized Enriched Score`), 0, 0.1)
  )

# Plot enrichment results by category
p <- ggplot(
  data,
  aes(
    x = `Normalized Enriched Score`,
    y = id,
    fill = category
  )
) +
  geom_col(
    position = position_dodge2(),
    orientation = "y",
    alpha = 0.6
  ) +
  geom_text(
    aes(
      x = padding,
      label = Description,
      size = size
    ),
    hjust = 0,
    show.legend = FALSE
  ) +
  scale_x_continuous(
    expand = expansion(mult = c(0, 0.1))
  ) +
  scale_size(range = c(3, 4)) +
  theme_classic() +
  theme(
    panel.background = element_blank(),
    panel.grid = element_blank(),
    axis.line.y = element_blank(),
    axis.title.y = element_blank(),
    axis.text.y = element_blank(),
    axis.ticks.y = element_blank()
  )

p

# Save plot as PDF
ggsave(
  "COL22A1_all_stage_enrichment.pdf",
  plot = p,
  width = 6,
  height = 5
)
