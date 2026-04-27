############################
# Transcriptome Data Preparation
############################

# Download TCGA-PAAD expression data (hg38)
# Download phenotype data (including tumor stage)
# Download survival data
# Data source:
# https://xenabrowser.net/datapages/?cohort=GDC%20TCGA%20Pancreatic%20Cancer%20(PAAD)

#------------------------------------------------------------
############################
# 1. Data Preprocessing
############################

library(dplyr)
library(tidyverse)

setwd("***")

# Load phenotype data
# read.delim is used because the file may contain irregular formatting and missing values
pheno <- read.delim(
  "TCGA-PAAD.GDC_phenotype.tsv.gz",
  header = TRUE,
  stringsAsFactors = FALSE,
  sep = "\t"
)

# Check tumor stage distribution
table(pheno$tumor_stage.diagnoses)

# Select Stage II samples (IIA and IIB)
stage2.info <- pheno[pheno$tumor_stage.diagnoses %in% c("stage iia","stage iib"),]

# Rename first column to "sample"
colnames(stage2.info)[1] <- "sample"

#------------------------------------------------------------
# Load survival data
# OS: 1 = death, 0 = alive
surv <- read.table(
  "TCGA-PAAD.survival.tsv",
  header = TRUE,
  stringsAsFactors = FALSE,
  sep = "\t"
)

# Merge phenotype and survival data
stage2.surv <- surv %>%
  inner_join(stage2.info, by = "sample") %>%
  select(sample, OS, X_PATIENT, OS.time)

#------------------------------------------------------------
# Remove normal samples (retain tumor samples only)
stage2.surv$sample.type <- ifelse(
  as.numeric(substr(stage2.surv$sample, 14, 15)) < 10,
  "tumor",
  "normal"
)

stage2.surv <- subset(stage2.surv, sample.type == "tumor")

# Check survival status distribution
table(stage2.surv$OS)
# 0 = alive, 1 = dead

#------------------------------------------------------------
# Define survival groups
# Long-term survival (LTS): OS > 2 years
# Short-term survival (STS): OS < 1 year & death

stage2.surv$OS.time.year <- stage2.surv$OS.time / 365

# LTS group
longsurv.info <- stage2.surv[
  which(stage2.surv$OS.time.year > 2),
]

# STS group
shortsurv.info <- stage2.surv[
  which(stage2.surv$OS.time.year < 1 & stage2.surv$OS == 1),
]

# Combine survival groups
allS <- rbind(longsurv.info, shortsurv.info)

# Assign survival labels
allS[which(allS$OS.time.year >= 2), "surv.state"] <- "LTS"
allS[which(allS$OS.time.year <= 1), "surv.state"] <- "STS"

#------------------------------------------------------------
# Load expression data (count and FPKM)
# check.names = FALSE prevents column name modification

expr.count <- read.table(
  "TCGA-PAAD.htseq_counts.tsv.gz",
  header = TRUE,
  stringsAsFactors = FALSE,
  sep = "\t",
  check.names = FALSE
)

expr.fpkm <- read.table(
  "TCGA-PAAD.htseq_fpkm.tsv.gz",
  header = TRUE,
  stringsAsFactors = FALSE,
  sep = "\t",
  check.names = FALSE
)

#------------------------------------------------------------
# Load gene annotation (Ensembl → Gene Symbol)
gene.info <- read.table(
  "gencode.v22.annotation.gene.probeMap",
  header = TRUE,
  stringsAsFactors = FALSE,
  sep = "\t"
)

colnames(gene.info)[1] <- "Ensembl_ID"

#------------------------------------------------------------
# Convert Ensembl IDs to gene symbols
# If multiple Ensembl IDs map to the same gene,
# keep the one with maximum expression value

expr.count.sym <- expr.count %>%
  inner_join(gene.info[, 1:2], by = "Ensembl_ID") %>%
  aggregate(. ~ gene, max) %>%
  select(-Ensembl_ID) %>%
  column_to_rownames(var = "gene")

expr.fpkm.sym <- expr.fpkm %>%
  inner_join(gene.info[, 1:2], by = "Ensembl_ID") %>%
  aggregate(. ~ gene, max) %>%
  select(-Ensembl_ID) %>%
  column_to_rownames(var = "gene")

#------------------------------------------------------------
# Extract Stage II expression data
# Identify overlapping samples with both survival and expression data

inter.sample <- intersect(colnames(expr.fpkm.sym), allS$sample)
length(inter.sample)

# Match sample order for FPKM matrix
site <- c()
for (i in 1:nrow(allS)) {
  site <- c(site, which(colnames(expr.fpkm.sym) == allS$sample[i]))
}

expr.fpkm.sym.stage2 <- expr.fpkm.sym[, site]

# Repeat for count matrix
site2 <- c()
for (i in 1:nrow(allS)) {
  site2 <- c(site2, which(colnames(expr.count.sym) == allS$sample[i]))
}

expr.count.sym.stage2 <- expr.count.sym[, site2]

#------------------------------------------------------------
# Reorder survival table to match expression data
site1 <- c()
for (i in 1:length(inter.sample)) {
  site1 <- c(site1, which(allS$sample == inter.sample[i]))
}

allS <- allS[site1,]

# Check group size
table(allS$surv.state)
# LTS / STS

#------------------------------------------------------------
# Export processed data

# Save phenotype data
stage2.pheno <- merge(allS, stage2.info, by = "sample")

write.table(
  stage2.pheno,
  file = "60sample.stage2.pheno.tsv",
  sep = "\t",
  row.names = FALSE,
  quote = FALSE
)

# Save expression matrices
write.table(
  expr.count.sym.stage2,
  "TCGA-PAAD.stage2.htseq_counts.symbol.tsv",
  col.names = TRUE,
  row.names = TRUE,
  quote = FALSE,
  sep = "\t"
)

write.table(
  expr.fpkm.sym.stage2,
  "TCGA-PAAD.stage2.htseq_fpkms.symbol.tsv",
  col.names = TRUE,
  row.names = TRUE,
  quote = FALSE,
  sep = "\t"
)

# Save survival data
write.table(
  allS,
  "TCGA-PAAD.stage2.survival.tsv",
  col.names = TRUE,
  row.names = FALSE,
  quote = FALSE,
  sep = "\t"
)
#-----------------------------------------------------------------------------------
############################
# 2. STS vs LTS Differential Expression Analysis
############################

setwd("***")

# Load processed count matrix and survival information
log2count <- read.table(
  "TCGA-PAAD.stage2.htseq_counts.symbol.tsv",
  header = TRUE,
  stringsAsFactors = FALSE,
  sep = "\t",
  check.names = FALSE,
  row.names = 1
)

allS <- read.table(
  "TCGA-PAAD.stage2.survival.tsv",
  header = TRUE,
  stringsAsFactors = FALSE,
  sep = "\t"
)

library(DESeq2)

# Convert log2-transformed counts back to integer raw counts
count <- round(2^log2count - 1, 0)
dim(count)

# Prepare sample annotation
library(tidyverse)

allS <- column_to_rownames(allS, var = "sample")
allS <- allS[order(allS$surv.state), ]

# Convert survival group to factor
allS$surv.state <- as.factor(allS$surv.state)

# Reorder count matrix according to the survival table
count <- count[, rownames(allS)]

#------------------------------------------------------------
# Filter lowly expressed genes automatically
library(edgeR)

dgelist <- edgeR::DGEList(
  counts = count,
  group = allS$surv.state
)

keep <- edgeR::filterByExpr(dgelist)
table(keep)

count <- count[keep, ]
dim(count)
# Example output:
# [1] 21396    60

#------------------------------------------------------------
# Differential expression analysis using DESeq2

dds <- DESeqDataSetFromMatrix(
  countData = count,
  colData = allS,
  design = ~ surv.state
)

dds <- DESeq(dds)

# Compare STS vs LTS
# Positive log2FoldChange indicates higher expression in STS
res <- results(
  dds,
  contrast = c("surv.state", "STS", "LTS")
)

summary(res)

# Save DESeq2 result object
save(res, file = "STS_vs_LTS_deseq2.rda")

#------------------------------------------------------------
# Select significantly differentially expressed genes
# Threshold: adjusted P value < 0.05 and |log2FC| >= 1

sel_res <- subset(
  res,
  padj < 0.05 & abs(log2FoldChange) >= 1
)

head(sel_res)
dim(sel_res)
# Example output:
# [1] 280   6

summary(sel_res)

#------------------------------------------------------------
# Build DEG result table

mydata <- data.frame(
  gene = rownames(sel_res),
  log2FoldChange = sel_res$log2FoldChange,
  pvalue = sel_res$pvalue,
  padj = sel_res$padj
)

# Annotate upregulated, downregulated, and non-significant genes
mydata[
  which(mydata$log2FoldChange >= 1 & mydata$padj < 0.05),
  "sig"
] <- "up"

mydata[
  which(mydata$log2FoldChange <= -1 & mydata$padj < 0.05),
  "sig"
] <- "down"

mydata[
  which(abs(mydata$log2FoldChange) <= 1 | mydata$padj >= 0.05),
  "sig"
] <- "none"

# Count downregulated genes
length(which(mydata$sig == "down"))
# Example output:
# 165 downregulated genes

# Count upregulated genes
length(which(mydata$sig == "up"))
# Example output:
# 115 upregulated genes

#------------------------------------------------------------
# Save significant DEGs between STS and LTS

write.csv(
  mydata,
  "STS.vs.LTS.stage2.DESeq2_sigdiffexp_logFC1_padj0.05_fpkm.csv",
  row.names = FALSE
)

############################
# 3. Clustering Heatmap of DEGs in C1/C2/C3
############################

# Plot heatmap
setwd("***")

# Load log2(FPKM) expression matrix
log2fpkm <- read.table(
  "TCGA-PAAD.stage2.htseq_fpkms.symbol.tsv",
  header = TRUE,
  stringsAsFactors = FALSE,
  sep = "\t",
  check.names = FALSE,
  row.names = 1
)

# Load significant DEGs from STS vs LTS analysis
mydata <- read.csv(
  "STS.vs.LTS.stage2.DESeq2_sigdiffexp_logFC1_padj0.05_fpkm.csv",
  header = TRUE,
  stringsAsFactors = FALSE
)

# Load survival information
allS <- read.table(
  "TCGA-PAAD.stage2.survival.tsv",
  header = TRUE,
  stringsAsFactors = FALSE,
  sep = "\t"
)

# Extract expression matrix of significant DEGs
diff.fpkm <- log2fpkm[mydata$gene, ]

library(pheatmap)

#------------------------------------------------------------
# Prepare column annotations

annCol <- data.frame(
  sample = allS$sample,
  surv.state = allS$surv.state,
  OS = as.character(allS$OS)
)

# Order samples by survival status
annCol <- annCol[order(annCol$surv.state), ]

# Set sample names as row names
rownames(annCol) <- annCol$sample

# Remove sample column after assigning row names
annCol <- annCol[, -1]

#------------------------------------------------------------
# Define annotation colors

annotation_colors <- list(
  surv.state = c(
    "LTS" = "#8ed4c8",
    "STS" = "#e58cb0"
  ),
  OS = c(
    "0" = "#93c6df",
    "1" = "#f4a783"
  )
)

#------------------------------------------------------------
# Plot heatmap

pdf("C1_C2_C3_clustering_heatmap.pdf", width = 7, height = 5)

bk <- c(
  seq(-2, -0.1, by = 0.01),
  seq(0.1, 2, by = 0.01)
)

htmap <- pheatmap(
  mat = diff.fpkm[, rownames(annCol)],
  scale = "row",
  border_color = NA,
  clustering_method = "ward.D2",
  clustering_distance_cols = "minkowski",
  annotation_col = annCol,
  annotation_colors = annotation_colors,
  show_colnames = FALSE,
  show_rownames = FALSE,
  angle_col = 90,
  cutree_cols = 3,
  cluster_cols = TRUE,
  color = c(
    colorRampPalette(colors = c("#6666FF", "white"))(length(bk) / 2),
    colorRampPalette(colors = c("white", "#FF6666"))(length(bk) / 2)
  ),
  legend_breaks = c(-2, 0, 2),
  breaks = bk
)

dev.off()

#------------------------------------------------------------
# Save DEG expression matrix used for heatmap

write.table(
  diff.fpkm[, rownames(annCol)],
  "TCGA-PAAD.stage2.htseq_diff.fpkms.logFC1_padj0.05.tsv",
  col.names = TRUE,
  row.names = TRUE,
  quote = FALSE,
  sep = "\t"
)

#------------------------------------------------------------
# Notes on clustering parameters
# ward.D2 + canberra: relatively poor clustering performance
# ward.D2 + manhattan: tested
# ward.D2 + binary: best performance without column clustering
# ward.D2 + minkowski: best performance with column clustering
# Therefore, ward.D2 + minkowski was selected for the final heatmap
#------------------------------------------------------------
############################
# 4. Survival Analysis of C1/C2/C3 Subgroups
############################

# Load survival data
surv <- read.table(
  "TCGA-PAAD.stage2.survival.tsv",
  header = TRUE,
  stringsAsFactors = FALSE,
  sep = "\t"
)

# Check subgroup distribution
table(surv$group)

# Convert subgroup variable to factor
surv$group <- factor(surv$group, levels = c("C1", "C2", "C3"))

class(surv$group)

library(survminer)
library(survival)

# Fit Kaplan-Meier survival curves
fit <- survfit(
  Surv(OS.time.year, OS) ~ group,
  data = surv
)

# Define subgroup colors
annotation_colors <- c(
  "C1" = "#ad2a47",
  "C2" = "#6aad6a",
  "C3" = "#009acd"
)

#------------------------------------------------------------
# Plot Kaplan-Meier survival curves

pdf("C.C1_C2_C3_survival.pdf", width = 4.5, height = 5.5)

ggsurvplot(
  fit,
  data = surv,
  pval = TRUE,
  conf.int = FALSE,
  risk.table = TRUE,
  risk.table.col = "group",
  palette = annotation_colors,
  size = 1,
  break.time.by = 1,
  legend.title = "",
  surv.median.line = "hv",
  ylab = "Survival probability (%)",
  xlab = "Time (years)",
  risk.table.y.text = FALSE
)

dev.off()

############################
# 5. Hallmark Enrichment Analysis of C1/C2/C3 Subgroups
############################

setwd("***")

# Load required packages
library(GSEABase)
library(fgsea)
library(data.table)
library(ggplot2)

#------------------------------------------------------------
# Run GSEA using fgsea

# Load differential expression results
mydata <- read.csv("C3.vs.other.stage2.DESeq2.csv")

# Prepare ranked gene list using log2 fold change
FCgenelist <- mydata$log2FoldChange
names(FCgenelist) <- mydata$gene

# Remove missing values
FCgenelist <- na.omit(FCgenelist)

# Load GMT file containing hallmark gene sets
gmt_file <- "***/h.all.v2025.1.Hs.symbols.gmt"

# Alternative gene set collections
# gmt_file <- "***/c5.all.v2025.1.Hs.symbols.gmt"
# gmt_file <- "***/c6.all.v2025.1.Hs.symbols.gmt"

hallmarks <- getGmt(gmt_file)

# Convert GMT object into a list format compatible with fgsea
msigdb_ids <- geneIds(hallmarks)

# Perform fgsea enrichment analysis
fgseaRes <- fgsea(
  pathways = msigdb_ids,
  stats = FCgenelist,
  eps = 0.0,
  minSize = 15,
  maxSize = 500,
  nproc = 1
)

# nproc = 1 is used to avoid parallel computing warnings

# View top enriched pathways
head(fgseaRes[order(pval), ])

# Save fgsea results
fwrite(
  fgseaRes,
  file = "C3.vs.other_hallmark.txt",
  sep = "\t",
  sep2 = c("", " ", "")
)

#------------------------------------------------------------
# Plot Hallmark enrichment results across C1/C2/C3

# Load summarized hallmark enrichment results for plotting
data <- read.csv("C1_C2_C3hallmark_plot.csv")

print(data)

# Calculate -log10 adjusted P value for visualization
data$log_padj <- -log10(data$padj)

#------------------------------------------------------------
# Dot plot of hallmark enrichment

pdf("C1_C2_C3_hallmark_dotplot.pdf", width = 10, height = 9)

ggplot(
  data,
  aes(
    x = group,
    y = pathway,
    size = log_padj,
    color = NES
  )
) +
  geom_point(shape = 16) +
  scale_size_continuous(
    range = c(3, 14)
  ) +
  scale_color_gradient2(
    low = "#83b2d3",
    mid = "white",
    high = "#fb8172",
    midpoint = 0
  ) +
  labs(
    size = "-log10(FDR)",
    color = "NES"
  ) +
  theme_minimal() +
  theme(
    axis.text.y = element_text(
      size = 12,
      family = "sans"
    ),
    axis.text.x = element_text(
      size = 12,
      family = "sans",
      angle = 45,
      hjust = 1
    ),
    axis.title = element_text(
      size = 12,
      family = "sans"
    ),
    plot.title = element_text(
      size = 14,
      family = "sans",
      hjust = 0.5
    ),
    legend.text = element_text(
      size = 12,
      family = "sans"
    ),
    legend.title = element_text(
      size = 12,
      family = "sans"
    ),
    legend.position = "right",
    panel.border = element_rect(
      color = "#808080",
      fill = NA,
      size = 1
    ),
    panel.grid.major = element_line(
      color = "gray",
      size = 0.2
    ),
    panel.grid.minor = element_line(
      color = "gray",
      size = 0.2,
      linetype = "dotted"
    )
  )

dev.off()
#-------------------------------------------------------------------------------
############################
# 6. ssGSEA-Based Immune Infiltration Analysis of C1/C2/C3
############################

# Preprocess expression data and order samples by C1/C2/C3 clusters

library(dplyr)

# Load log2(FPKM) expression matrix
log2fpkm <- read.table(
  "TCGA-PAAD.stage2.htseq_fpkms.symbol.tsv",
  header = TRUE,
  stringsAsFactors = FALSE,
  sep = "\t",
  check.names = FALSE,
  row.names = 1
)

# Load subgroup information
allS <- read.table(
  "qTCGA-PAAD.stage2.survival.cc.result.tsv",
  header = TRUE,
  stringsAsFactors = FALSE,
  sep = "\t"
)

# Order samples by cluster
allS <- allS %>% arrange(cluster)

# Reorder expression matrix according to sample order
log2fpkm <- log2fpkm[, allS$sample]

# Check whether sample order is consistent
identical(colnames(log2fpkm), allS$sample)

# Save reordered expression matrix
write.table(
  log2fpkm,
  "C1_C2_C3.order.log2fpkm.txt",
  sep = "\t",
  row.names = TRUE,
  col.names = NA,
  quote = FALSE
)

#-------------------------------------------------------------------------------
# Run ssGSEA analysis

setwd("***")

# BiocManager::install("GSVA")
library(tidyverse)
library(data.table)
library(GSVA)

# Prepare expression matrix
# Rows represent genes and columns represent samples
expr <- read.table(
  "C1_C2_C3.order.log2fpkm.txt",
  sep = "\t",
  row.names = 1,
  check.names = FALSE,
  header = TRUE
)

# Convert expression data to matrix format
expr <- as.matrix(expr)

# Load immune cell marker gene sets
load("cellMarker_ssGSEA.Rda")

# Create ssGSEA parameter object
gsvaPar <- ssgseaParam(
  exprData = expr,
  geneSets = cellMarker,
  normalize = TRUE
)

# Run ssGSEA using GSVA
gsva_data <- gsva(gsvaPar, verbose = FALSE)

# Alternative syntax for older GSVA versions:
# gsva_data <- gsva(expr, cellMarker, method = "ssgsea")

# Transpose ssGSEA result to sample-by-cell-type format
im_ssgsea <- gsva_data %>%
  t() %>%
  as.data.frame()

# Check whether row names match sample order
identical(rownames(im_ssgsea), allS$sample)

# Add cluster annotation
im_ssgsea_cluster <- cbind(
  im_ssgsea,
  cluster = allS$cluster
)

# Save ssGSEA result with cluster annotation
write.table(
  im_ssgsea_cluster,
  "60sample_ssGSEA_res.txt",
  sep = "\t",
  row.names = TRUE,
  col.names = NA,
  quote = FALSE
)

#-------------------------------------------------------------------------------
# Plot ssGSEA immune infiltration scores

# Load ssGSEA result with subgroup annotation
data <- read.table(
  "60sample_ssGSEA_res.txt",
  sep = "\t",
  row.names = 1,
  check.names = FALSE,
  stringsAsFactors = FALSE,
  header = TRUE
)

# Convert cluster to factor
data$cluster <- as.factor(data$cluster)

class(data$cluster)
table(data$cluster)

library(ggsci)
library(tidyr)
library(ggpubr)
library(ggplot2)
library(tibble)
library(dplyr)

# Convert data into long format for plotting
a <- data %>%
  tibble::rownames_to_column("sample")

b <- gather(
  a,
  key = ssGSEA,
  value = Expression,
  -c(cluster, sample)
)

# Define custom colors according to cluster levels
my_colors <- c("#6aad6a", "#009acd", "#ad2a47")

# Select statistical test according to the number of groups
group_n <- length(unique(data$cluster))
test_method <- ifelse(group_n == 2, "wilcox.test", "kruskal.test")

#-------------------------------------------------------------------------------
# Boxplot without jitter points

pdf("F.C1_C2_C3_ssGSEA.pdf", width = 15, height = 5)

ggboxplot(
  b,
  x = "ssGSEA",
  y = "Expression",
  color = "cluster",
  fill = NA,
  palette = my_colors,
  outlier.shape = 19,
  outlier.size = 1,
  lwd = 0.4
) +
  stat_compare_means(
    aes(group = cluster),
    method = test_method,
    label = "p.signif",
    symnum.args = list(
      cutpoints = c(0, 0.001, 0.01, 0.05, 1),
      symbols = c("***", "**", "*", "ns")
    )
  ) +
  theme(
    text = element_text(size = 12, family = "sans"),
    axis.text.x = element_text(angle = 45, hjust = 1)
  )

dev.off()

#-------------------------------------------------------------------------------
# Boxplot with jitter points

pdf("F.C1_C2_C3_ssGSEA_with_jitter.pdf", width = 15, height = 5)

ggboxplot(
  b,
  x = "ssGSEA",
  y = "Expression",
  color = "cluster",
  fill = NA,
  palette = my_colors,
  lwd = 0.3,
  add = "jitter",
  add.params = list(
    shape = 19,
    size = 0.8,
    color = "cluster"
  )
) +
  stat_compare_means(
    aes(group = cluster),
    method = test_method,
    label = "p.signif",
    symnum.args = list(
      cutpoints = c(0, 0.001, 0.01, 0.05, 1),
      symbols = c("***", "**", "*", "ns")
    )
  ) +
  theme(
    text = element_text(size = 12, family = "sans"),
    axis.text.x = element_text(angle = 45, hjust = 1)
  )

dev.off()
#--------------------------------------------------------------------------
############################
# 7. ESTIMATE Analysis of C1/C2/C3 Subgroups
############################

setwd("***")

# Install ESTIMATE package if needed
# install.packages("estimate", repos = "http://R-Forge.R-project.org")

# Load ESTIMATE package
library(estimate)

# Load expression matrix of tumor samples
exp <- read.table(
  "C1_C2_C3.order.log2fpkm.txt",
  sep = "\t",
  row.names = 1,
  check.names = FALSE,
  stringsAsFactors = FALSE,
  header = TRUE
)

#--------------------------------------------------------------------------
# Filter genes by matching them with the ESTIMATE built-in gene signatures
# For RNA-seq data, log2(TPM + 1) or log2(FPKM + 1) is recommended to avoid negative values

filterCommonGenes(
  input.f = "C1_C2_C3.order.log2fpkm.txt",
  output.f = "C1_C2_C3.order.log2fpkm.gct",
  id = "GeneSymbol"
)

#--------------------------------------------------------------------------
# Calculate stromal, immune, ESTIMATE, and tumor purity scores

estimateScore(
  input.ds = "C1_C2_C3.order.log2fpkm.gct",
  output.ds = "estimate_scores.gct",
  platform = "affymetrix"
)

# Note:
# The platform parameter is set to "affymetrix" according to ESTIMATE package requirements.
# This option is also commonly used for RNA-seq input after appropriate normalization.

#--------------------------------------------------------------------------
# Extract ESTIMATE scores

scores <- read.table(
  "estimate_scores.gct",
  skip = 2,
  header = TRUE,
  row.names = 1
)

# Restore TCGA sample IDs by replacing "." with "-"
colnames(scores)[-1] <- gsub("\\.", "-", colnames(scores)[-1])

# Transpose the score matrix so that samples are rows and scores are columns
scores_t <- as.data.frame(t(scores))

# Save ESTIMATE score table
write.csv(scores_t, "estimate_scores.csv")

# Load ESTIMATE scores
estimate_scores <- read.csv("estimate_scores.csv")

#--------------------------------------------------------------------------
# Prepare data for visualization

library(dplyr)
library(tidyr)
library(ggpubr)
library(ggsci)

plot_df <- estimate_scores %>%
  select(sample, StromalScore, ImmuneScore, ESTIMATEScore, TumorPurity) %>%
  pivot_longer(
    cols = -sample,
    names_to = "panel.group",
    values_to = "expr"
  ) %>%
  left_join(
    select(allS, sample, cluster),
    by = "sample"
  ) %>%
  mutate(
    group = factor(cluster),
    panel.group = factor(
      panel.group,
      levels = c(
        "StromalScore",
        "ImmuneScore",
        "ESTIMATEScore",
        "TumorPurity"
      )
    )
  ) %>%
  tidyr::drop_na(group)

#--------------------------------------------------------------------------
# Plot ESTIMATE-related scores across C1/C2/C3 subgroups
# Each panel represents one score and compares all clusters separately

my_colors <- c("#6aad6a", "#009acd", "#ad2a47")

pdf("I.C1_C2_C3_ESTIMATE_scores.pdf", width = 10, height = 3.5)

ggboxplot(
  plot_df,
  x = "group",
  y = "expr",
  color = "group",
  lwd = 0.4,
  facet.by = "panel.group",
  ncol = 4,
  ylab = "Score",
  xlab = "Group"
) +
  scale_color_manual(values = my_colors) +
  stat_compare_means(
    method = "kruskal.test",
    label = "p.signif",
    label.y.npc = 0.98
  ) +
  theme(
    axis.text.x = element_text(angle = 45, hjust = 1),
    text = element_text(family = "sans", size = 12),
    legend.position = "none"
  )

dev.off()
#--------------------------------------------------------------------------
############################
# 8. Immune-Related Scores: CYT, CTL, and MHC
############################

setwd("***")

rm(list = ls())

library(ggpubr)
library(reshape2)
library(dplyr)

# Load ordered log2(FPKM) expression matrix
fpkm <- read.table(
  "C1_C2_C3.order.log2fpkm.txt",
  sep = "\t",
  row.names = 1,
  check.names = FALSE,
  header = TRUE
)

# Load C1/C2/C3 subgroup information
allS <- read.table(
  "qTCGA-PAAD.stage2.survival.cc.result.tsv",
  header = TRUE,
  stringsAsFactors = FALSE,
  sep = "\t"
)

# Keep sample and cluster information only
allS <- allS[, -c(2:7)]

# Order samples by cluster
allS <- allS %>% arrange(cluster)

# Check whether expression matrix and clinical annotation are matched
identical(colnames(fpkm), allS$sample)

#--------------------------------------------------------------------------
# Calculate immune-related scores

# Cytolytic activity score
CYT <- colMeans(fpkm[c("GZMA", "PRF1"), ])

# Cytotoxic T lymphocyte-related score
CTL <- colMeans(fpkm[c("CD8A", "GZMA", "GZMB", "PRF1"), ])

#--------------------------------------------------------------------------
# Prepare data in long format for plotting

mydata <- data.frame(
  sample = rep(allS$sample, 2),
  expr = c(CYT, CTL),
  panel.group = factor(
    rep(c("CYT", "CTL"), each = length(allS$sample))
  ),
  group = rep(allS$cluster, 2)
)

# Define custom colors for C1/C2/C3
my_colors <- c("#6aad6a", "#009acd", "#ad2a47")

#--------------------------------------------------------------------------
# Plot CYT and CTL scores across C1/C2/C3 subgroups

pdf("G.C1_C2_C3_immune_scores.pdf", width = 4.5, height = 3)

ggboxplot(
  mydata,
  x = "group",
  y = "expr",
  color = "group",
  size = 0.4,
  add.params = list(size = 1),
  facet.by = "panel.group",
  ylab = "Score",
  xlab = "Group"
) +
  scale_color_manual(values = my_colors) +
  stat_compare_means(
    method = "kruskal.test",
    label = "p.signif",
    label.y.npc = 0.98
  ) +
  theme(
    axis.text.x = element_text(angle = 45, hjust = 1),
    text = element_text(family = "sans", size = 12),
    legend.position = "none"
  )

dev.off()
#-----------------------------------------------------------------------------------
#--------------------------------------------------------------------------
############################
# 9. Immune Checkpoint Gene Expression
############################

library(reshape2)
library(ggpubr)

# Gene symbols:
# PD-1  = PDCD1
# PD-L1 = CD274
# PD-L2 = PDCD1LG2

# Define immune checkpoint genes
genes <- c("PDCD1", "CD274", "PDCD1LG2", "CTLA4", "LAG3", "TIGIT")

# Extract expression values of selected genes
gene_expr <- fpkm[genes, ]

# Transpose expression matrix and add sample information
gene_expr_df <- as.data.frame(t(gene_expr))
gene_expr_df$sample <- rownames(gene_expr_df)

# Check whether sample order is consistent
identical(rownames(gene_expr_df), allS$sample)

# Add C1/C2/C3 subgroup information
gene_expr_df$group <- allS$cluster

# Convert data into long format
gene_expr_long <- reshape2::melt(
  gene_expr_df,
  id.vars = c("sample", "group"),
  variable.name = "gene",
  value.name = "expr"
)

# Define custom colors according to cluster levels
my_colors <- c("#6aad6a", "#009acd", "#ad2a47")

#--------------------------------------------------------------------------
# Plot immune checkpoint gene expression across C1/C2/C3 subgroups

pdf("C1_C2_C3_immune_checkpoint_genes.pdf", width = 15, height = 3.5)

ggboxplot(
  gene_expr_long,
  x = "group",
  y = "expr",
  color = "group",
  size = 0.4,
  lwd = 0.4,
  add.params = list(size = 1),
  facet.by = "gene",
  ncol = 6,
  ylim = c(0, 3),
  ylab = "Expression",
  xlab = "Group"
) +
  scale_color_manual(values = my_colors) +
  stat_compare_means(
    method = "kruskal.test",
    label = "p.signif",
    label.y.npc = 0.7
  ) +
  theme(
    axis.text.x = element_text(angle = 45, hjust = 1),
    text = element_text(family = "sans", size = 12),
    legend.position = "none"
  )

dev.off()
#-----------------------------------------------------------------------
############################
# 10. Risk Score Model Construction (LASSO + Cox)
############################

# Set working directory
setwd("***")

rm(list = ls())

# Load required packages
library(survival)
library(dplyr)
library(forestplot)
library(glmnet)
library(tidyverse)

#------------------------------------------------------------
# Load expression and survival data

log2fpkm <- read.table(
  "TCGA-PAAD.stage2.htseq_fpkms.symbol.tsv",
  header = TRUE,
  stringsAsFactors = FALSE,
  sep = "\t",
  check.names = FALSE,
  row.names = 1
)

# Gene list: genes specifically upregulated in C1 and C3
mydata <- read.csv("genelist.csv")

allS <- read.table(
  "TCGA-PAAD.stage2.survival.tsv",
  header = TRUE,
  stringsAsFactors = FALSE,
  sep = "\t"
)

#------------------------------------------------------------
# Extract gene expression matrix

a <- log2fpkm[mydata$gene, ]
diff.fpkm <- as.data.frame(t(a))

# Add sample column
diff.fpkm <- rownames_to_column(diff.fpkm, var = "sample")

# Merge with survival data
diff.exp <- merge(allS, diff.fpkm, by = "sample")

#------------------------------------------------------------
# Prepare input for Cox regression

# X: gene expression matrix
x <- as.matrix(diff.exp[, 9:ncol(diff.exp)])

# Y: survival object
y <- Surv(time = diff.exp$OS.time, event = diff.exp$OS)

#------------------------------------------------------------
# LASSO regression (feature selection)

lasso <- glmnet(
  x, y,
  family = "cox",
  alpha = 1,
  nlambda = 1000
)

pdf("A.lasso_plot.pdf", width = 7, height = 5)
plot(lasso)
dev.off()

# Cross-validation to determine optimal lambda
set.seed(123)

lasso_fit <- cv.glmnet(
  x, y,
  family = "cox",
  alpha = 1,
  nfolds = 10,
  maxit = 20000
)

pdf("B.lasso_fit.pdf", width = 7, height = 5)
plot(lasso_fit)
dev.off()

# Extract optimal lambda
best_lambda <- lasso_fit$lambda.min

# Fit final LASSO model
lasso_model <- glmnet(
  x, y,
  family = "cox",
  alpha = 1,
  lambda = best_lambda
)

# Extract selected genes (non-zero coefficients)
coef_lasso <- coef(lasso_model)
lasso_genes <- rownames(coef_lasso)[which(coef_lasso != 0)]

print(lasso_genes)

#------------------------------------------------------------
# Univariate Cox regression for selected genes

Coxoutput <- NULL

for (g in lasso_genes) {
  
  cox <- coxph(
    Surv(OS.time, OS) ~ diff.exp[, g],
    data = diff.exp
  )
  
  coxSummary <- summary(cox)
  
  Coxoutput <- rbind.data.frame(
    Coxoutput,
    data.frame(
      gene = g,
      HR = as.numeric(coxSummary$coefficients[, "exp(coef)"])[1],
      coef = as.numeric(coxSummary$coefficients[, "coef"])[1],
      z = as.numeric(coxSummary$coefficients[, "z"])[1],
      pvalue = as.numeric(coxSummary$coefficients[, "Pr(>|z|)"])[1],
      lower = as.numeric(coxSummary$conf.int[, 3][1]),
      upper = as.numeric(coxSummary$conf.int[, 4][1]),
      stringsAsFactors = FALSE
    )
  )
}

#------------------------------------------------------------
# Remove outliers based on HR using IQR method

HR_IQR <- IQR(Coxoutput$HR)
HR_Q1 <- quantile(Coxoutput$HR, 0.25)
HR_Q3 <- quantile(Coxoutput$HR, 0.75)

HR_lower_bound <- HR_Q1 - 1.5 * HR_IQR
HR_upper_bound <- HR_Q3 + 1.5 * HR_IQR

# Identify outliers
HR_outliers <- Coxoutput %>%
  filter(HR < HR_lower_bound | HR > HR_upper_bound)

print("Outlier genes based on HR:")
print(HR_outliers)

# Filter out outliers
Coxoutput_filtered <- Coxoutput %>%
  filter(HR >= HR_lower_bound & HR <= HR_upper_bound)

print("Filtered genes:")
print(Coxoutput_filtered)

#------------------------------------------------------------
# Select significant genes (p < 0.05)

Coxoutput_filtered <- arrange(Coxoutput_filtered, pvalue)

gene_sig <- Coxoutput_filtered %>%
  filter(pvalue < 0.05)

gene_sig_sorted <- gene_sig %>%
  arrange(pvalue)

#------------------------------------------------------------
# Prepare data for forest plot

topgene <- gene_sig_sorted

tabletext <- cbind(
  c("Gene", topgene$gene),
  c("HR", format(round(topgene$HR, 3), nsmall = 3)),
  c("lower 95%CI", format(round(topgene$lower, 3), nsmall = 3)),
  c("upper 95%CI", format(round(topgene$upper, 3), nsmall = 3)),
  c("pvalue", format(round(topgene$pvalue, 3), nsmall = 3))
)

#------------------------------------------------------------
# Plot forest plot

pdf("C.forest_plot.pdf", width = 7, height = 7)

forestplot(
  labeltext = tabletext,
  mean = c(NA, as.numeric(topgene$HR)),
  lower = c(NA, as.numeric(topgene$lower)),
  upper = c(NA, as.numeric(topgene$upper)),
  graph.pos = 5,
  graphwidth = unit(.25, "npc"),
  fn.ci_norm = "fpDrawDiamondCI",
  col = fpColors(
    box = "#00A896",
    lines = "#02C39A",
    zero = "black"
  ),
  boxsize = 0.4,
  lwd.ci = 1,
  ci.vertices.height = 0.1,
  ci.vertices = TRUE,
  zero = 1,
  lwd.zero = 1,
  xticks = c(0.5, 1, 1.5),
  lwd.xaxis = 1,
  xlab = "Hazard ratios",
  txt_gp = fpTxtGp(
    label = gpar(cex = 1),
    ticks = gpar(cex = 0.85),
    xlab = gpar(cex = 1),
    title = gpar(cex = 1.5)
  ),
  hrzl_lines = list(
    "1" = gpar(lwd = 1, col = "black"),
    "2" = gpar(lwd = 1, col = "black"),
    "12" = gpar(lwd = 1, col = "black")
  ),
  lineheight = unit(.75, "cm"),
  colgap = unit(0.3, "cm"),
  mar = unit(rep(1.5, times = 4), "cm"),
  new_page = FALSE
)

dev.off()

################################################################################
# Calculate Risk Score and Stratify Patients
################################################################################

# Extract significant genes and corresponding Cox regression coefficients
selected_genes <- gene_sig_sorted$gene
selected_coefs <- gene_sig_sorted$coef

# Extract clinical information
meta_info <- diff.exp[, 1:8]

# Extract expression matrix of selected genes
expr_selected <- diff.exp[, selected_genes]

# Combine clinical information and selected gene expression matrix
diff.exp.selected <- cbind(meta_info, expr_selected)

# Ensure regression coefficients are numeric
selected_coefs <- as.numeric(selected_coefs)

# Calculate risk score using the formula:
# risk score = sum(gene expression × corresponding coefficient)
risk_score <- as.matrix(expr_selected) %*% selected_coefs

# Add risk score to the data frame
diff.exp.selected$risk_score <- as.numeric(risk_score)

# Divide patients into high- and low-risk groups based on median risk score
diff.exp.selected$risk_group <- ifelse(
  diff.exp.selected$risk_score > median(diff.exp.selected$risk_score),
  "High",
  "Low"
)

# Check median risk score
median(diff.exp.selected$risk_score)
# Example output:
# [1] 14.69461

# Save risk score and risk group information
write.csv(diff.exp.selected, "risk_group.csv", row.names = FALSE)

################################################################################
# Kaplan-Meier Survival Analysis
################################################################################

library(survival)
library(survminer)

# Fit Kaplan-Meier survival curves
fit <- survfit(
  Surv(OS.time.year, OS) ~ risk_group,
  data = diff.exp.selected
)

# Plot survival curves
pdf("I.TCGA_stageII_survival.pdf", width = 5, height = 6)

ggsurvplot(
  fit,
  data = diff.exp.selected,
  pval = TRUE,
  conf.int = TRUE,
  risk.table = TRUE,
  risk.table.col = "risk_group",
  palette = "hue",
  size = 1,
  break.time.by = 1,
  legend.title = "",
  surv.median.line = "hv",
  ylab = "Survival probability (%)",
  xlab = "Time (years)",
  risk.table.y.text = FALSE
)

dev.off()

################################################################################
# Risk Score Distribution Plot
################################################################################

library(ggplot2)
library(pheatmap)

# Sort patients by increasing risk score
diff.exp.selected <- diff.exp.selected[order(diff.exp.selected$risk_score), ]

# Add patient index after sorting
diff.exp.selected$index <- 1:nrow(diff.exp.selected)

# Plot risk score distribution
pdf("TCGA_stageII_risk_score_distribution.pdf", width = 6, height = 3)

ggplot(
  diff.exp.selected,
  aes(x = index, y = risk_score, color = risk_group)
) +
  geom_point(size = 2) +
  scale_color_manual(
    values = c("Low" = "#8ed4c8", "High" = "#e58cb0")
  ) +
  labs(
    title = "Risk Score Distribution",
    x = "Patients (increasing risk score)",
    y = "Risk Score"
  ) +
  theme_minimal() +
  theme(
    panel.grid.major = element_blank(),
    panel.grid.minor = element_blank(),
    plot.title = element_text(hjust = 0.5),
    panel.border = element_rect(
      color = "black",
      fill = NA,
      size = 0.5
    )
  )

dev.off()

################################################################################
# Survival Status Distribution Plot
################################################################################

pdf("TCGA_stageII_survival_status_distribution.pdf", width = 6, height = 3)

ggplot(
  diff.exp.selected,
  aes(x = index, y = OS.time.year, color = as.factor(OS))
) +
  geom_point(size = 2) +
  scale_color_manual(
    values = c("0" = "#FFCC99", "1" = "#9999FF"),
    labels = c("Alive", "Death")
  ) +
  labs(
    title = "Survival Status Distribution",
    x = "Patients (increasing risk score)",
    y = "OS Time (years)",
    color = "OS Status"
  ) +
  theme_minimal() +
  theme(
    axis.text.x = element_blank(),
    axis.ticks.x = element_blank(),
    plot.title = element_text(hjust = 0.5),
    panel.border = element_rect(
      color = "black",
      fill = NA,
      size = 0.5
    ),
    panel.grid.major.y = element_blank(),
    panel.grid.minor.y = element_blank(),
    panel.grid.major.x = element_blank(),
    panel.grid.minor.x = element_blank()
  )

dev.off()

################################################################################
# Heatmap of Risk Gene Expression
################################################################################

# Extract expression matrix of selected genes after sorting by risk score
expr_mat_ordered <- as.matrix(diff.exp.selected[, selected_genes])
rownames(expr_mat_ordered) <- diff.exp.selected$index

# Create column annotation based on risk group
ann <- data.frame(
  Risk = diff.exp.selected$risk_group
)

rownames(ann) <- diff.exp.selected$index

# Define heatmap color breaks
bk <- c(
  seq(-2, -0.1, by = 0.01),
  seq(0.1, 2, by = 0.01)
)

# Define annotation colors
ann_colors <- list(
  Risk = c(
    "High" = "#e58cb0",
    "Low" = "#8ed4c8"
  )
)

# Plot heatmap of selected risk genes
pdf("TCGA_stageII_risk_gene_expression_heatmap.pdf", width = 5, height = 3)

pheatmap(
  t(expr_mat_ordered),
  cluster_cols = FALSE,
  cluster_rows = TRUE,
  annotation_col = ann,
  annotation_colors = ann_colors,
  scale = "row",
  show_colnames = FALSE,
  show_rownames = TRUE,
  treeheight_row = 10,
  legend_breaks = c(-2, 0, 2),
  color = c(
    colorRampPalette(colors = c("#66B2FF", "white"))(length(bk) / 2),
    colorRampPalette(colors = c("white", "#FF6666"))(length(bk) / 2)
  ),
  fontsize = 10,
  breaks = bk
  # border_color = NA
)

dev.off()

############################################################
# Expression Differences of Risk Genes Across C1/C2/C3
############################################################

# Optional: retain only C1 and C3 samples
# diff.exp <- diff.exp[diff.exp$cluster %in% c(1, 3), ]

# Extract clinical information
meta_info <- diff.exp[, 1:8]

# Extract expression matrix of selected risk genes
expr_selected <- diff.exp[, selected_genes]

# Combine clinical information and selected gene expression matrix
diff.exp.selected <- cbind(meta_info, expr_selected)

library(ggplot2)
library(reshape2)
library(ggpubr)

#------------------------------------------------------------
# Select genes of interest

genes_of_interest <- c(
  "KRT13", "IL20RB", "AMIGO2", "KRT7", "RARRES3",
  "PTGES", "CASC8", "DEFB1", "AIM2", "CCAT1"
)

df_sub <- diff.exp.selected[, c("group", genes_of_interest)]

#------------------------------------------------------------
# Convert data into long format

df_long <- melt(
  df_sub,
  id.vars = "group",
  variable.name = "gene",
  value.name = "Expression"
)

# Convert cluster labels to factor and set display order
df_long$clusters <- factor(
  df_long$group,
  levels = c("C1", "C2", "C3")
)

#------------------------------------------------------------
# Plot expression levels of risk genes across C1/C2/C3

pdf("C1_C2_C3_risk_gene_expression.pdf", width = 7, height = 5)

ggplot(
  df_long,
  aes(x = gene, y = Expression, color = clusters)
) +
  geom_boxplot(
    fill = NA,
    outlier.shape = 19,
    outlier.size = 1,
    width = 0.4,
    lwd = 0.4
  ) +
  stat_compare_means(
    aes(group = clusters),
    label = "p.signif",
    method = "kruskal.test"
  ) +
  scale_color_manual(
    values = c(
      "C1" = "#6aad6a",
      "C2" = "#009acd",
      "C3" = "#ad2a47"
    )
  ) +
  labs(
    x = "Gene",
    y = "Expression (log2FPKM)",
    color = "Group"
  ) +
  theme_minimal() +
  theme(
    axis.text.x = element_text(
      angle = 45,
      hjust = 1,
      vjust = 1,
      size = 12
    ),
    axis.text.y = element_text(size = 12),
    axis.title = element_text(size = 14, face = "bold"),
    legend.position = "top",
    panel.grid.major = element_blank(),
    panel.grid.minor = element_blank(),
    panel.border = element_rect(
      color = "black",
      fill = NA,
      size = 0.5
    )
  )

dev.off()

################################################################################
# CPTAC Validation
################################################################################

# Load CPTAC expression and survival data
fpkm <- read.table(
  "PDAC_RNAseq_isoform_FPKM_log2_Tumor.txt",
  header = TRUE,
  stringsAsFactors = FALSE,
  sep = "\t",
  check.names = FALSE,
  row.names = 1
)

surv <- read.table(
  "PDAC_survival.txt",
  header = TRUE,
  stringsAsFactors = FALSE,
  sep = "\t",
  check.names = FALSE,
  row.names = 1
)

# Remove transcript version numbers
# Example: ENST00000000233.10 -> ENST00000000233
transcript_ids <- gsub("\\..*", "", rownames(fpkm))

library(biomaRt)
library(dplyr)

# Connect to Ensembl BioMart
ensembl <- useEnsembl(
  biomart = "ensembl",
  dataset = "hsapiens_gene_ensembl",
  mirror = "useast"
)

# Query transcript-to-gene annotation
transcript_to_symbol <- getBM(
  attributes = c(
    "ensembl_transcript_id",
    "external_gene_name",
    "ensembl_gene_id"
  ),
  filters = "ensembl_transcript_id",
  values = transcript_ids,
  mart = ensembl
)

# Merge gene annotation with expression matrix
fpkm_with_symbol <- fpkm %>%
  mutate(
    ensembl_transcript_id = rownames(fpkm),
    transcript_id_no_version = transcript_ids
  ) %>%
  left_join(
    transcript_to_symbol,
    by = c("transcript_id_no_version" = "ensembl_transcript_id")
  )

#------------------------------------------------------------
# Extract target risk genes

target_genes <- c(
  "KRT13", "IL20RB", "AMIGO2", "KRT7",
  "PLAAT4", "PTGES", "CASC8"
)

fpkm_target <- fpkm_with_symbol %>%
  dplyr::filter(external_gene_name %in% target_genes)

head(fpkm_target)

# Identify numeric expression columns
numeric_cols <- sapply(fpkm_target, is.numeric)

# Keep numeric expression columns and gene symbol column
data_subset <- fpkm_target[
  ,
  c(which(numeric_cols), which(colnames(fpkm_target) == "external_gene_name"))
]

# Aggregate multiple transcripts mapped to the same gene
# The maximum expression value is retained for each gene
max_values <- aggregate(
  . ~ external_gene_name,
  data = data_subset,
  FUN = max
)

# Set gene symbols as row names
rownames(max_values) <- max_values[, 1]

# Remove gene symbol column
max_values <- max_values[, -1]

# Transpose expression matrix to sample-by-gene format
exp <- as.data.frame(t(max_values))

# Check whether expression and survival data have matched samples
identical(rownames(exp), rownames(surv))

# Combine survival data and expression data
exp_surv <- cbind(surv, exp)

# Remove samples with missing values
exp_surv <- na.omit(exp_surv)

#------------------------------------------------------------
# Calculate CPTAC risk scores using the TCGA-derived model

# Extract selected genes and corresponding Cox coefficients
selected_genes <- gene_sig_sorted$gene
selected_coefs <- gene_sig_sorted$coef

# Extract clinical information
meta_info <- exp_surv[, 1:4]

# Rename PLAAT4 to RARRES3 to match the TCGA-derived model
colnames(exp_surv)[colnames(exp_surv) == "PLAAT4"] <- "RARRES3"

# Optional: restrict analysis to Stage II samples
# pheno <- read.table(
#   "PDAC_meta.txt",
#   sep = "\t",
#   row.names = 1,
#   check.names = FALSE,
#   stringsAsFactors = FALSE,
#   header = TRUE
# )
# pheno_stage2 <- pheno[pheno$Stage == "Stage II", ]
# exp_surv <- exp_surv[rownames(pheno_stage2), ]
# exp_surv <- na.omit(exp_surv)

# Extract expression matrix of selected model genes
expr_selected <- exp_surv[, selected_genes]

# Optional: match clinical metadata after filtering
# meta_info <- meta_info[rownames(pheno_stage2), ]
# meta_info <- na.omit(meta_info)

# Combine clinical information with selected gene expression matrix
diff.exp.selected <- cbind(meta_info, expr_selected)

# Ensure Cox coefficients are numeric
selected_coefs <- as.numeric(selected_coefs)

# Calculate risk score:
# risk score = sum(gene expression × corresponding coefficient)
risk_score <- as.matrix(expr_selected) %*% selected_coefs

# Add risk score to the validation dataset
diff.exp.selected$risk_score <- as.numeric(risk_score)

# Define high- and low-risk groups using the TCGA-derived cutoff
diff.exp.selected$risk_group <- ifelse(
  diff.exp.selected$risk_score > 14.69461,
  "High",
  "Low"
)

# Convert overall survival time from days to years
diff.exp.selected$OS_years <- diff.exp.selected$OS_days / 365

#------------------------------------------------------------
# Kaplan-Meier survival analysis in the CPTAC cohort

library(survival)
library(survminer)

fit <- survfit(
  Surv(OS_years, OS_event) ~ risk_group,
  data = diff.exp.selected
)

pdf("CPTAC_all_stage_survival.pdf", width = 5, height = 6)

ggsurvplot(
  fit,
  data = diff.exp.selected,
  pval = TRUE,
  conf.int = TRUE,
  risk.table = TRUE,
  risk.table.col = "risk_group",
  palette = "hue",
  size = 1,
  break.time.by = 1,
  legend.title = "",
  surv.median.line = "hv",
  ylab = "Survival probability (%)",
  xlab = "Time (years)",
  risk.table.y.text = FALSE
)

dev.off()
################################################################################
# CPTAC Risk Score Distribution and Risk Gene Heatmap
################################################################################

library(ggplot2)
library(pheatmap)

# Sort samples by increasing risk score
diff.exp.selected <- diff.exp.selected[order(diff.exp.selected$risk_score), ]

# Add patient index after sorting
diff.exp.selected$index <- 1:nrow(diff.exp.selected)

################################################################################
# Risk Score Distribution Plot
################################################################################

pdf("CPTAC_all_stage_risk_score_distribution.pdf", width = 6, height = 3)

ggplot(diff.exp.selected, aes(x = index, y = risk_score, color = risk_group)) +
  geom_point(size = 2) +
  scale_color_manual(values = c("Low" = "#8ed4c8", "High" = "#e58cb0")) +
  labs(
    title = "Risk Score Distribution",
    x = "Patients (increasing risk score)",
    y = "Risk Score"
  ) +
  theme_minimal() +
  theme(
    panel.grid.major = element_blank(),
    panel.grid.minor = element_blank(),
    plot.title = element_text(hjust = 0.5),
    panel.border = element_rect(color = "black", fill = NA, size = 0.5)
  )

dev.off()

################################################################################
# Survival Status Distribution Plot
################################################################################

pdf("CPTAC_all_stage_survival_status_distribution.pdf", width = 6, height = 3)

ggplot(diff.exp.selected, aes(x = index, y = OS_years, color = as.factor(OS_event))) +
  geom_point(size = 2) +
  scale_color_manual(
    values = c("0" = "#FFCC99", "1" = "#9999FF"),
    labels = c("Alive", "Death")
  ) +
  labs(
    title = "Survival Status Distribution",
    x = "Patients (increasing risk score)",
    y = "OS Time (years)",
    color = "OS Status"
  ) +
  theme_minimal() +
  theme(
    axis.text.x = element_blank(),
    axis.ticks.x = element_blank(),
    plot.title = element_text(hjust = 0.5),
    panel.border = element_rect(color = "black", fill = NA, size = 0.5),
    panel.grid.major.y = element_blank(),
    panel.grid.minor.y = element_blank(),
    panel.grid.major.x = element_blank(),
    panel.grid.minor.x = element_blank()
  )

dev.off()

################################################################################
# Heatmap of Risk Gene Expression
################################################################################

# Extract expression matrix of selected risk genes after sorting
expr_mat_ordered <- as.matrix(diff.exp.selected[, selected_genes])
rownames(expr_mat_ordered) <- diff.exp.selected$index

# Create annotation based on risk group
ann <- data.frame(Risk = diff.exp.selected$risk_group)
rownames(ann) <- diff.exp.selected$index

# Define heatmap color scale
bk <- c(seq(-2, -0.1, by = 0.01), seq(0.1, 2, by = 0.01))

# Define annotation colors
ann_colors <- list(
  Risk = c(
    High = "#e58cb0",
    Low = "#8ed4c8"
  )
)

pdf("CPTAC_all_stage_risk_gene_expression_heatmap.pdf", width = 5, height = 3)

pheatmap(
  t(expr_mat_ordered),
  cluster_cols = FALSE,
  cluster_rows = TRUE,
  annotation_col = ann,
  annotation_colors = ann_colors,
  scale = "row",
  show_colnames = FALSE,
  show_rownames = TRUE,
  treeheight_row = 10,
  legend_breaks = c(-2, 0, 2),
  color = c(
    colorRampPalette(colors = c("#66B2FF", "white"))(length(bk) / 2),
    colorRampPalette(colors = c("white", "#FF6666"))(length(bk) / 2)
  ),
  fontsize = 10,
  breaks = bk,
  border_color = NA
)

dev.off()

################################################################################
# TCGA All-Stage Validation of the Risk Score Model
################################################################################

library(tidyverse)
library(dplyr)
library(tibble)

# Load TCGA-PAAD survival data
# OS: 1 = death, 0 = alive
surv <- read.table(
  "TCGA-PAAD.survival.tsv",
  header = TRUE,
  stringsAsFactors = FALSE,
  sep = "\t"
)

# Keep tumor samples only
surv$sample.type <- ifelse(
  as.numeric(substr(surv$sample, 14, 15)) < 10,
  "tumor",
  "normal"
)

tumor.surv <- subset(surv, sample.type == "tumor")

# Convert survival time from days to years
tumor.surv$OS.time.year <- tumor.surv$OS.time / 365

# Load TCGA-PAAD FPKM expression matrix
# check.names = FALSE prevents R from modifying sample IDs
expr.fpkm <- read.table(
  "TCGA-PAAD.htseq_fpkm.tsv.gz",
  header = TRUE,
  stringsAsFactors = FALSE,
  sep = "\t",
  check.names = FALSE
)

# Load Ensembl-to-gene symbol annotation file
gene.info <- read.table(
  "gencode.v22.annotation.gene.probeMap",
  header = TRUE,
  stringsAsFactors = FALSE,
  sep = "\t"
)

colnames(gene.info)[1] <- "Ensembl_ID"

# Convert Ensembl IDs to gene symbols
# If multiple Ensembl IDs map to the same gene symbol,
# retain the maximum expression value for that gene
expr.fpkm.sym <- expr.fpkm %>%
  inner_join(gene.info[, 1:2], by = "Ensembl_ID") %>%
  aggregate(. ~ gene, max) %>%
  dplyr::select(-Ensembl_ID) %>%
  column_to_rownames(var = "gene")

# Retain primary tumor samples containing "01A"
filtered_samples <- grep("01A", colnames(expr.fpkm.sym), value = TRUE)

# Extract primary tumor expression matrix
fpkm_train_filtered <- expr.fpkm.sym[, filtered_samples]

# Identify samples with both survival and expression data
inter.sample <- intersect(colnames(expr.fpkm.sym), tumor.surv$sample)
length(inter.sample)

# Extract expression matrix for overlapping samples
expr.fpkm.sym.subset <- expr.fpkm.sym[, inter.sample]

# Define model genes
genes <- c(
  "KRT13", "IL20RB", "AMIGO2", "KRT7",
  "RARRES3", "PTGES", "CASC8"
)

# Extract model gene expression
expr.fpkm.sym.genes <- expr.fpkm.sym.subset[
  rownames(expr.fpkm.sym.subset) %in% genes,
]

# Transpose matrix to sample-by-gene format
expr.fpkm.sym.genes <- as.data.frame(t(expr.fpkm.sym.genes))

# Add sample ID column
expr.fpkm.sym.genes <- rownames_to_column(
  expr.fpkm.sym.genes,
  var = "sample"
)

# Merge survival data with gene expression matrix
exp.surv <- merge(
  tumor.surv,
  expr.fpkm.sym.genes,
  by = "sample"
)

# Save merged all-stage TCGA dataset
write.csv(
  exp.surv,
  file = "exp.surv.allstage8.csv",
  row.names = FALSE
)

################################################################################
# Calculate Risk Score in the TCGA All-Stage Cohort
################################################################################

# Load TCGA-derived model coefficients
gene_sig_sorted <- read.csv("gene_sig_sorted.csv")

# Load merged expression-survival dataset
exp.surv <- read.csv(
  "exp.surv.allstage8.csv",
  check.names = FALSE
)

# Extract selected model genes and corresponding coefficients
selected_genes <- gene_sig_sorted$gene
selected_coefs <- gene_sig_sorted$coef

# Extract clinical information
meta_info <- exp.surv[, 1:6]

# Extract selected gene expression matrix
expr_selected <- exp.surv[, selected_genes]

# Convert expression values to numeric
expr_selected[] <- lapply(expr_selected, as.numeric)

# Convert expression data to matrix
expr_selected <- as.matrix(expr_selected)

# Convert coefficients to numeric
selected_coefs <- as.numeric(selected_coefs)

# Combine clinical information and selected gene expression matrix
diff.exp.selected <- cbind(meta_info, expr_selected)

# Calculate risk score:
# risk score = sum(gene expression × corresponding coefficient)
risk_score <- expr_selected %*% selected_coefs

# Add risk score to the dataset
diff.exp.selected$risk_score <- as.numeric(risk_score)

# Define high- and low-risk groups using the TCGA Stage II-derived cutoff
diff.exp.selected$risk_group <- ifelse(
  diff.exp.selected$risk_score > 14.69461,
  "High",
  "Low"
)

################################################################################
# Kaplan-Meier Survival Analysis in the TCGA All-Stage Cohort
################################################################################

library(survival)
library(survminer)

fit <- survfit(
  Surv(OS.time.year, OS) ~ risk_group,
  data = diff.exp.selected
)

pdf("TCGA_all_stage_survival.pdf", width = 5, height = 6)

ggsurvplot(
  fit,
  data = diff.exp.selected,
  pval = TRUE,
  conf.int = TRUE,
  risk.table = TRUE,
  risk.table.col = "risk_group",
  palette = "hue",
  size = 1,
  break.time.by = 1,
  legend.title = "",
  surv.median.line = "hv",
  ylab = "Survival probability (%)",
  xlab = "Time (years)",
  risk.table.y.text = FALSE
)

dev.off()
################################################################################
# TCGA All-Stage Risk Score Distribution and Risk Gene Heatmap
################################################################################

library(ggplot2)
library(pheatmap)

# Sort samples by increasing risk score
diff.exp.selected <- diff.exp.selected[order(diff.exp.selected$risk_score), ]

# Add patient index after sorting
diff.exp.selected$index <- 1:nrow(diff.exp.selected)

################################################################################
# Risk Score Distribution Plot
################################################################################

pdf("TCGA_all_stage_risk_score_distribution.pdf", width = 6, height = 3)

ggplot(diff.exp.selected, aes(x = index, y = risk_score, color = risk_group)) +
  geom_point(size = 2) +
  scale_color_manual(values = c("Low" = "#8ed4c8", "High" = "#e58cb0")) +
  labs(
    title = "Risk Score Distribution",
    x = "Patients (increasing risk score)",
    y = "Risk Score"
  ) +
  theme_minimal() +
  theme(
    panel.grid.major = element_blank(),
    panel.grid.minor = element_blank(),
    plot.title = element_text(hjust = 0.5),
    panel.border = element_rect(color = "black", fill = NA, size = 0.5)
  )

dev.off()

################################################################################
# Survival Status Distribution Plot
################################################################################

pdf("TCGA_all_stage_survival_status_distribution.pdf", width = 6, height = 3)

ggplot(diff.exp.selected, aes(x = index, y = OS.time.year, color = as.factor(OS))) +
  geom_point(size = 2) +
  scale_color_manual(
    values = c("0" = "#FFCC99", "1" = "#9999FF"),
    labels = c("Alive", "Death")
  ) +
  labs(
    title = "Survival Status Distribution",
    x = "Patients (increasing risk score)",
    y = "OS Time (years)",
    color = "OS Status"
  ) +
  theme_minimal() +
  theme(
    axis.text.x = element_blank(),
    axis.ticks.x = element_blank(),
    plot.title = element_text(hjust = 0.5),
    panel.border = element_rect(color = "black", fill = NA, size = 0.5),
    panel.grid.major.y = element_blank(),
    panel.grid.minor.y = element_blank(),
    panel.grid.major.x = element_blank(),
    panel.grid.minor.x = element_blank()
  )

dev.off()

################################################################################
# Heatmap of Risk Gene Expression
################################################################################

# Extract expression matrix of selected risk genes after sorting
expr_mat_ordered <- as.matrix(diff.exp.selected[, selected_genes])
rownames(expr_mat_ordered) <- diff.exp.selected$index

# Create annotation based on risk group
ann <- data.frame(Risk = diff.exp.selected$risk_group)
rownames(ann) <- diff.exp.selected$index

# Define heatmap color scale
bk <- c(
  seq(-2, -0.1, by = 0.01),
  seq(0.1, 2, by = 0.01)
)

# Define annotation colors
ann_colors <- list(
  Risk = c(
    High = "#e58cb0",
    Low = "#8ed4c8"
  )
)

pdf("TCGA_all_stage_risk_gene_expression_heatmap.pdf", width = 5, height = 3)

pheatmap(
  t(expr_mat_ordered),
  cluster_cols = FALSE,
  cluster_rows = TRUE,
  annotation_col = ann,
  annotation_colors = ann_colors,
  scale = "row",
  show_colnames = FALSE,
  show_rownames = TRUE,
  treeheight_row = 10,
  legend_breaks = c(-2, 0, 2),
  color = c(
    colorRampPalette(colors = c("#66B2FF", "white"))(length(bk) / 2),
    colorRampPalette(colors = c("white", "#FF6666"))(length(bk) / 2)
  ),
  fontsize = 10,
  breaks = bk
  # border_color = NA
)

dev.off()