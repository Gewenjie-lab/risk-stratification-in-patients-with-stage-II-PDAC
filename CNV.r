################################################################################
# Prepare GISTIC2.0 Input Files from TCGA-PAAD CNV Segments
################################################################################

setwd("***")

rm(list = ls())

################################################################################
# Download and Prepare Masked Copy Number Segment Data
################################################################################

library(TCGAbiolinks)

f <- "masked.Rdata"

# Download TCGA-PAAD Masked Copy Number Segment data if not already available
# Masked Copy Number Segment data have germline-related CNV regions removed
if (!file.exists(f)) {
  
  query <- GDCquery(
    project = "TCGA-PAAD",
    data.category = "Copy Number Variation",
    data.type = "Masked Copy Number Segment"
  )
  
  GDCdownload(query)
  
  seg <- GDCprepare(query)
  
  colnames(seg)
  
  # Reorder columns to match GISTIC2.0 input format
  seg <- seg[, c(7, 2:6)]
  
  save(seg, file = f)
  
  write.table(
    seg,
    file = "seg.txt",
    row.names = FALSE,
    quote = FALSE,
    sep = "\t"
  )
}

# Load processed segment data
load(f)

head(seg)

# Check the number of unique samples
length(unique(seg$Sample))

################################################################################
# Retain Primary Tumor Samples Only
################################################################################

# Keep primary tumor samples with sample type code "01"
k <- as.numeric(substr(seg$Sample, 14, 15)) == 1

seg <- seg[k, ]

# Shorten TCGA barcode to the sample-level identifier
seg$Sample <- substr(seg$Sample, 1, 16)

# Save filtered segment file
write.table(
  seg,
  file = "seg.txt",
  row.names = FALSE,
  quote = FALSE,
  sep = "\t"
)

################################################################################
# Split Segment Files by Survival Group
################################################################################

library(tidyverse)

# Load segment file
seg <- read.table(
  "seg.txt",
  sep = "\t",
  check.names = FALSE,
  stringsAsFactors = FALSE,
  header = TRUE
)

# Load clinical survival information
clin <- read.table(
  "TCGA-PAAD.stage2.survival.tsv",
  header = TRUE,
  stringsAsFactors = FALSE,
  sep = "\t"
)

# Split clinical data into long- and short-survival groups
clin_long <- clin[clin$surv.state == "long", ]
clin_short <- clin[clin$surv.state == "short", ]

# Merge segment data with long-survival clinical data
seg_long <- merge(
  seg,
  clin_long,
  by.x = "Sample",
  by.y = "sample",
  all.x = FALSE,
  all.y = FALSE
)

# Keep only GISTIC2.0 segment columns
seg_long <- seg_long[, 1:6]

# Check sample number
length(unique(seg_long$Sample))

# Merge segment data with short-survival clinical data
seg_short <- merge(
  seg,
  clin_short,
  by.x = "Sample",
  by.y = "sample",
  all.x = FALSE,
  all.y = FALSE
)

# Keep only GISTIC2.0 segment columns
seg_short <- seg_short[, 1:6]

# Check sample number
length(unique(seg_short$Sample))

# Combine short- and long-survival segment files
seg_all <- rbind(seg_short, seg_long)

# Check total sample number
length(unique(seg_all$Sample))

# Save segment files for GISTIC2.0
write.table(
  seg_long,
  file = "seg_long.txt",
  row.names = FALSE,
  quote = FALSE,
  sep = "\t"
)

write.table(
  seg_short,
  file = "seg_short.txt",
  row.names = FALSE,
  quote = FALSE,
  sep = "\t"
)

write.table(
  seg_all,
  file = "seg_all.txt",
  row.names = FALSE,
  quote = FALSE,
  sep = "\t"
)

################################################################################
# Prepare Marker File for GISTIC2.0
################################################################################

# Load SNP6 hg38 marker file
hg38_marker_file <- read.delim(
  "snp6.na35.remap.hg38.subset.txt.gz"
)

# Remove markers located in frequent germline CNV regions
hg_marker_file <- hg38_marker_file[
  hg38_marker_file$freqcnv == "FALSE",
]

# Keep required columns for GISTIC2.0 marker file
hg_marker_file <- hg_marker_file[, c(1, 2, 3)]

# Rename columns according to GISTIC2.0 marker format
colnames(hg_marker_file) <- c(
  "Marker Name",
  "Chromosome",
  "Marker Position"
)

# Save marker file
write.table(
  hg_marker_file,
  file = "marker.txt",
  row.names = FALSE,
  quote = FALSE,
  sep = "\t"
)
#-------------------------------------------------------------------------------------
############################
# CNV Landscape Plot for the Short-Survival Group
############################

rm(list = ls())
setwd("***")

library(BSgenome.Hsapiens.UCSC.hg38)
library(ggplot2)
library(ggsci)

# Extract chromosome names and lengths from the hg38 reference genome
df <- data.frame(
  chromName = seqnames(BSgenome.Hsapiens.UCSC.hg38),
  chromlength = seqlengths(BSgenome.Hsapiens.UCSC.hg38)
)

# Create numeric chromosome IDs to match the Chromosome column in scores.gistic
df$chromNum <- 1:length(df$chromName)

# Retain autosomes only, because the original CNV file does not include sex chromosomes
df <- df[1:22, ]

# Convert chromosome length to numeric before cumulative calculation
df$chromlengthCumsum <- cumsum(as.numeric(df$chromlength))

# Calculate chromosome start positions from zero
df$chormStartPosFrom0 <- c(0, df$chromlengthCumsum[-nrow(df)])

# Calculate chromosome midpoint positions for labeling
tmp_middle <- diff(c(0, df$chromlengthCumsum)) / 2
df$chromMidelePosFrom0 <- df$chormStartPosFrom0 + tmp_middle

# Load GISTIC2.0 score file
scores <- read.table(
  "scores.gistic",
  sep = "\t",
  header = TRUE,
  stringsAsFactors = FALSE
)

# Convert chromosome-specific positions to genome-wide coordinates
chromID <- scores$Chromosome
scores$StartPos <- scores$Start + df$chormStartPosFrom0[chromID]
scores$EndPos <- scores$End + df$chormStartPosFrom0[chromID]

# Convert deletion G-scores to negative values for visualization
scores[scores$Type == "Del", "G.score"] <- scores[scores$Type == "Del", "G.score"] * -1

# Set alternating y positions for chromosome labels
df$ypos <- rep(c(0.2, 0.25), 11)

# Plot genome-wide CNV G-score landscape
pdf("G.score_short_cnv.pdf", width = 15, height = 1.5)

ggplot(scores, aes(StartPos, G.score)) +
  geom_area(
    aes(group = Type, fill = factor(Type, levels = c("Del", "Amp")))
  ) +
  scale_fill_lancet(
    guide = guide_legend(reverse = TRUE),
    name = "Type"
  ) +
  geom_vline(
    data = df,
    mapping = aes(xintercept = chromlengthCumsum),
    linetype = 2
  ) +
  geom_text(
    data = df,
    aes(x = chromMidelePosFrom0, y = ypos, label = chromName)
  ) +
  scale_x_continuous(
    expand = c(0, -1000),
    limits = c(0, 2.9e9),
    name = NULL,
    labels = NULL
  ) +
  ylim(-0.3, 0.3) +
  theme_minimal() +
  theme(
    legend.position = "top",
    axis.text.y = element_text(color = "black", size = 14),
    axis.title.y = element_text(color = "black", size = 16)
  )

dev.off()

#-------------------------------------------------------------------------------------
############################
# CNV Landscape Plot for the Long-Survival Group
############################

rm(list = ls())
setwd("***")

library(BSgenome.Hsapiens.UCSC.hg38)
library(ggplot2)
library(ggsci)

# Extract chromosome names and lengths from the hg38 reference genome
df <- data.frame(
  chromName = seqnames(BSgenome.Hsapiens.UCSC.hg38),
  chromlength = seqlengths(BSgenome.Hsapiens.UCSC.hg38)
)

# Create numeric chromosome IDs to match the Chromosome column in scores.gistic
df$chromNum <- 1:length(df$chromName)

# Retain autosomes only, because the original CNV file does not include sex chromosomes
df <- df[1:22, ]

# Convert chromosome length to numeric before cumulative calculation
df$chromlengthCumsum <- cumsum(as.numeric(df$chromlength))

# Calculate chromosome start positions from zero
df$chormStartPosFrom0 <- c(0, df$chromlengthCumsum[-nrow(df)])

# Calculate chromosome midpoint positions for labeling
tmp_middle <- diff(c(0, df$chromlengthCumsum)) / 2
df$chromMidelePosFrom0 <- df$chormStartPosFrom0 + tmp_middle

# Load GISTIC2.0 score file
scores <- read.table(
  "scores.gistic",
  sep = "\t",
  header = TRUE,
  stringsAsFactors = FALSE
)

# Convert chromosome-specific positions to genome-wide coordinates
chromID <- scores$Chromosome
scores$StartPos <- scores$Start + df$chormStartPosFrom0[chromID]
scores$EndPos <- scores$End + df$chormStartPosFrom0[chromID]

# Convert deletion G-scores to negative values for visualization
scores[scores$Type == "Del", "G.score"] <- scores[scores$Type == "Del", "G.score"] * -1

# Set alternating y positions for chromosome labels
df$ypos <- rep(c(0.2, 0.25), 11)

# Plot genome-wide CNV G-score landscape
pdf("G.score_long_cnv.pdf", width = 15, height = 1.5)

ggplot(scores, aes(StartPos, G.score)) +
  geom_area(
    aes(group = Type, fill = factor(Type, levels = c("Del", "Amp")))
  ) +
  scale_fill_lancet(
    guide = guide_legend(reverse = TRUE),
    name = "Type"
  ) +
  geom_vline(
    data = df,
    mapping = aes(xintercept = chromlengthCumsum),
    linetype = 2
  ) +
  geom_text(
    data = df,
    aes(x = chromMidelePosFrom0, y = ypos, label = chromName)
  ) +
  scale_x_continuous(
    expand = c(0, -1000),
    limits = c(0, 2.9e9),
    name = NULL,
    labels = NULL
  ) +
  ylim(-0.3, 0.3) +
  theme_minimal() +
  theme(
    legend.position = "top",
    axis.text.y = element_text(color = "black", size = 14),
    axis.title.y = element_text(color = "black", size = 16)
  )

dev.off()
################################################################################
# Chr12 Amplification Fraction Analysis
################################################################################

# Load GISTIC2.0 thresholded gene-level CNV results from the short-survival group
setwd("***")

short <- read.table(
  "all_thresholded.by_genes.txt",
  sep = "\t",
  header = TRUE,
  check.names = FALSE,
  stringsAsFactors = FALSE
)

#-------------------------------------------------------------------------------
# Load GISTIC2.0 thresholded gene-level CNV results from the long-survival group
setwd("***")

long <- read.table(
  "all_thresholded.by_genes.txt",
  sep = "\t",
  header = TRUE,
  check.names = FALSE,
  stringsAsFactors = FALSE
)

#-------------------------------------------------------------------------------
# Merge short- and long-survival CNV matrices by gene annotation columns
merged_df <- merge(
  short,
  long,
  by = c("Gene Symbol", "Locus ID", "Cytoband"),
  all = TRUE
)

# Save merged CNV matrix
write.table(
  merged_df,
  file = "merged_df_all.tsv",
  sep = "\t",
  row.names = FALSE,
  quote = FALSE,
  col.names = TRUE
)

#-------------------------------------------------------------------------------
# Extract genes located on chromosome 12

a <- merged_df[
  grep("^12[[:alpha:]]", merged_df$Cytoband),
]

# Alternative: extract a specific cytoband
# a <- merged_df[merged_df$Cytoband == "12p13.33", ]

unique(a$Cytoband)

# Copy the data frame to avoid modifying the original object
b <- a

# Convert CNV values into categorical labels
# Values < 0 are defined as deletions
# Values > 0 are defined as amplifications
b[, -c(1:3)] <- lapply(
  b[, -c(1:3)],
  function(x) {
    ifelse(x < 0, "del", ifelse(x > 0, "amp", x))
  }
)

#-------------------------------------------------------------------------------
# Calculate the fraction of Chr12-amplified genes for each sample

amp_percentage <- colSums(b[, -c(1:3)] == "amp") / nrow(b)

df <- data.frame(
  sample = names(amp_percentage),
  amp_Percentage = amp_percentage
)

#-------------------------------------------------------------------------------
# Plot density distribution of Chr12 amplification fraction

library(ggplot2)

plot <- ggplot(df, aes(x = amp_Percentage)) +
  geom_density(fill = "#f87669", alpha = 0.5) +
  labs(
    x = "Fraction of Chr12 amplification",
    y = "Density"
  ) +
  theme_minimal() +
  theme(
    panel.grid = element_blank()
  )

# Save plot as PDF
save_path <- "***/chr12_amp_density_plot.pdf"

ggsave(
  save_path,
  plot = plot,
  width = 3,
  height = 3.5
)
################################################################################
# Survival Analysis Based on Chr12 Amplification Status
################################################################################

setwd("***")

# Load Stage II survival data
surv <- read.table(
  "TCGA-PAAD.stage2.survival.tsv",
  header = TRUE,
  stringsAsFactors = FALSE,
  sep = "\t"
)

# Define Chr12 amplification status
# Samples with Chr12 amplification fraction > 0.5 are classified as "amp"
# Other samples are classified as "intact"
df$group <- ifelse(
  df$amp_Percentage > 0.5,
  "amp",
  "intact"
)

# Merge survival data with Chr12 amplification information
f <- merge(
  surv,
  df,
  by = "sample"
)

# Save Chr12 amplification group information
write.table(
  f,
  "chr12_amp_intact_group.tsv",
  col.names = TRUE,
  row.names = TRUE,
  quote = FALSE,
  sep = "\t"
)

library(survminer)
library(survival)

# Fit Kaplan-Meier survival curves
fit <- survfit(
  Surv(OS.time.year, OS) ~ group,
  data = f
)

# Plot Kaplan-Meier survival curves
plot <- ggsurvplot(
  fit,
  data = f,
  pval = TRUE,
  conf.int = FALSE,
  risk.table = FALSE,
  risk.table.col = "group",
  palette = "hue",
  size = 1,
  break.time.by = 1,
  legend.title = "",
  surv.median.line = "hv",
  ylab = "Survival probability (%)",
  xlab = "Time (years)",
  risk.table.y.text = FALSE
)

plot

# Save plot as PDF
save_path <- "***/chr12_amp_survival.pdf"

ggsave(
  save_path,
  plot = plot$plot,
  width = 3.5,
  height = 3.5
)
################################################################################
# Cox Regression Analysis for Chr12 Cytoband Amplification
################################################################################

# Define chromosome 12 cytobands
cytobands <- c(
  "12p13.31", "12q13.13", "12q24.31", "12p12.1", "12q12",
  "12q24.11", "12q24.12", "12q21.31", "12q23.1", "12q13.12",
  "12q24.33", "12p13.33", "12p12.3", "12q14.1", "12p13.32",
  "12q23.3", "12p11.1", "12q13.11", "12p11.21", "12q13.3",
  "12p13.1", "12q23.2", "12p11.23", "12q21.33", "12q21.1",
  "12q14.2", "12q21.2", "12p13.2", "12q15", "12q24.23",
  "12q13.2", "12q21.32", "12q24.22", "12q22", "12q14.3",
  "12p11.22", "12q24.13", "12q24.32", "12p12.2", "12q24.21"
)

# Alternatively, use all cytobands present in the Chr12 CNV matrix
cytobands <- unique(a$Cytoband)

# Initialize result list
cox_results <- list()

for (cytoband in cytobands) {
  
  # Extract genes located in the current cytoband
  a <- merged_df[merged_df$Cytoband == cytoband, ]
  
  if (nrow(a) == 0) next
  
  b <- a
  
  # Convert thresholded CNV values into categorical labels
  # Values < 0: deletion
  # Values > 0: amplification
  # Values = 0: neutral
  b[, -c(1:3)] <- lapply(
    b[, -c(1:3)],
    function(x) {
      ifelse(x < 0, "del", ifelse(x > 0, "amp", "neutral"))
    }
  )
  
  # Calculate amplification fraction for each sample in this cytoband
  amp_percentage <- colSums(b[, -c(1:3)] == "amp") / nrow(b)
  
  df <- data.frame(
    sample = names(amp_percentage),
    amp_Percentage = amp_percentage,
    stringsAsFactors = FALSE
  )
  
  # Define amplification status
  # Samples with amplification fraction > 0.5 are classified as amplified
  df$group <- factor(
    ifelse(
      df$amp_Percentage > 0.5 + .Machine$double.eps,
      "amp",
      "intact"
    ),
    levels = c("intact", "amp")
  )
  
  # Skip cytobands with only one group
  if (length(unique(df$group)) < 2) {
    cox_results[[cytoband]] <- data.frame(
      Cytoband = cytoband,
      Coef = NA,
      HR = NA,
      P_Value = NA,
      CI_Lower = NA,
      CI_Upper = NA
    )
    next
  }
  
  # Merge survival data with cytoband amplification status
  f <- merge(
    surv,
    df,
    by = "sample"
  )
  
  if (nrow(f) == 0) next
  
  # Fit Cox proportional hazards model with error handling
  cox_model <- tryCatch(
    coxph(
      Surv(OS.time.year, OS) ~ group,
      data = f
    ),
    error = function(e) NULL
  )
  
  if (is.null(cox_model)) next
  
  # Extract Cox regression results
  sum_cox <- summary(cox_model)
  
  cox_results[[cytoband]] <- data.frame(
    Cytoband = cytoband,
    Coef = sum_cox$coefficients["groupamp", "coef"],
    HR = sum_cox$conf.int["groupamp", "exp(coef)"],
    P_Value = sum_cox$coefficients["groupamp", "Pr(>|z|)"],
    CI_Lower = sum_cox$conf.int["groupamp", "lower .95"],
    CI_Upper = sum_cox$conf.int["groupamp", "upper .95"]
  )
}

# Combine Cox regression results
cox_results_df <- do.call(rbind, cox_results)

# Select significant cytobands
significant_results <- cox_results_df[
  cox_results_df$P_Value < 0.05,
]

################################################################################
# Forest Plot of Significant Chr12 Cytobands
################################################################################

library(forestplot)
library(dplyr)

# Sort significant cytobands by HR
significant_sorted <- significant_results %>%
  arrange(HR)

# Prepare forest plot label table
table_text <- cbind(
  c("Cytoband", as.character(significant_sorted$Cytoband)),
  c(
    "HR (95% CI)",
    sprintf(
      "%.2f (%.2f-%.2f)",
      significant_sorted$HR,
      significant_sorted$CI_Lower,
      significant_sorted$CI_Upper
    )
  ),
  c(
    "P Value",
    ifelse(
      significant_sorted$P_Value < 0.001,
      "<0.001",
      sprintf("%.3f", significant_sorted$P_Value)
    )
  )
)

# Prepare HR and confidence interval matrix
estimate_matrix <- rbind(
  rep(NA, 3),
  cbind(
    significant_sorted$HR,
    significant_sorted$CI_Lower,
    significant_sorted$CI_Upper
  )
)

# Draw forest plot
forestplot(
  labeltext = table_text,
  mean = estimate_matrix,
  graph.pos = 2,
  is.summary = c(TRUE, rep(FALSE, nrow(significant_sorted))),
  col = fpColors(
    box = "#2c7bb6",
    line = "darkblue"
  ),
  xlab = "Hazard Ratio (HR)",
  xlog = TRUE,
  grid = structure(
    1,
    gp = gpar(lty = 2, col = "gray60")
  ),
  txt_gp = fpTxtGp(
    label = gpar(cex = 1.1),
    ticks = gpar(cex = 0.9),
    xlab = gpar(cex = 1.2)
  ),
  boxsize = 0.25,
  lwd.ci = 2.5,
  clip = c(
    min(significant_sorted$CI_Lower) * 0.9,
    max(significant_sorted$CI_Upper) * 1.1
  ),
  line.margin = 0.25
)

dev.off()
################################################################################
# Gene-Level CNV Differential Analysis on Chromosome 12
################################################################################

library(GeoTcgaData)
library(tinyarray)
library(dplyr)

rm(list = ls())

################################################################################
# Load GISTIC2.0 Gene-Level Thresholded CNV Data
################################################################################

# Short-survival group
setwd("***")

all_thr_short <- read.delim(
  "all_thresholded.by_genes.txt",
  row.names = 1,
  check.names = FALSE
)

# Long-survival group
setwd("***")

all_thr_long <- read.delim(
  "all_thresholded.by_genes.txt",
  row.names = 1,
  check.names = FALSE
)

################################################################################
# Extract Target Chr12 Cytobands
################################################################################

target_cytobands <- c(
  "12q13.13", "12p12.1", "12q12", "12q13.12", "12p12.3",
  "12q14.1", "12p11.1", "12q13.11", "12p11.21", "12q13.3",
  "12p13.1", "12p11.23", "12q21.1", "12q14.2", "12p13.2",
  "12q15", "12q13.2", "12q14.3", "12p11.22", "12p12.2"
)

# Extract genes located in target cytobands
all_short <- all_thr_short[
  all_thr_short$Cytoband %in% target_cytobands,
]

all_long <- all_thr_long[
  all_thr_long$Cytoband %in% target_cytobands,
]

# Sort genes by row names to ensure matched order
all_thr_long_sorted <- all_long[order(rownames(all_long)), ]
all_thr_short_sorted <- all_short[order(rownames(all_short)), ]

# Check whether genes are aligned between groups
identical(
  rownames(all_thr_long_sorted),
  rownames(all_thr_short_sorted)
)

################################################################################
# Prepare CNV Matrix for Differential CNV Analysis
################################################################################

# Remove annotation columns and keep sample CNV values only
cnv_short <- all_thr_short_sorted[, -(1:2)]
cnv_long <- all_thr_long_sorted[, -(1:2)]

# Binarize thresholded CNV values
# Gain/amplification: 1
# Loss/deletion: -1
# Neutral: 0
cnv_short[cnv_short >= 1] <- 1
cnv_short[cnv_short <= -1] <- -1

cnv_long[cnv_long >= 1] <- 1
cnv_long[cnv_long <= -1] <- -1

# Create group labels
group_short <- rep("short", ncol(cnv_short))
group_long <- rep("long", ncol(cnv_long))

# Combine CNV matrices and group labels
cnv <- cbind(cnv_short, cnv_long)
group <- factor(c(group_short, group_long))

# Temporarily replace row names with numeric IDs for differential_CNV()
rownames(cnv) <- 1:nrow(cnv)

################################################################################
# Differential CNV Analysis
################################################################################

diffcnv <- differential_CNV(
  cnvData = cnv,
  sampleGroup = group,
  method = "fisher",
  adjust.method = "BH"
)

# Restore gene names
diffcnv$gene <- rownames(all_thr_long_sorted)
rownames(cnv) <- rownames(all_thr_long_sorted)

# Check differential CNV results
head(diffcnv)

# Count genes with nominal P value < 0.05
table(diffcnv$P.Value < 0.05)

# Extract significant CNV genes
significant_genes <- diffcnv[
  diffcnv$P.Value < 0.05,
]

# Sort significant genes by P value
significant_genes_sorted <- significant_genes %>%
  arrange(P.Value)

################################################################################
# Fisher Test for Gain Frequency of Significant Genes
################################################################################

gene_list <- c(
  "LRMP", "CASC1", "ETFRF1", "KRAS", "BCAT1", "C12orf77",
  "LINC00477", "LOC101928471", "LOC645177", "ARNTL2",
  "ARNTL2-AS1", "ASUN"
)

# Extract CNV matrix of significant genes
gene.cnv <- cnv[significant_genes_sorted$gene, ]

# Transpose to sample-by-gene format
gene.cnv <- as.data.frame(t(gene.cnv))

# Convert CNV values to gain / nongain labels
gene_status <- as.data.frame(
  apply(
    gene.cnv,
    2,
    function(x) ifelse(x > 0, "gain", "nongain")
  )
)

gene_cnvs <- cbind(
  sample = rownames(gene_status),
  gene_status
)

# Load survival information
surv <- read.table(
  "TCGA-PAAD.stage2.survival.tsv",
  header = TRUE,
  stringsAsFactors = FALSE,
  sep = "\t"
)

# Keep sample and survival group information
surv1 <- surv[, c(1, 6, 7)]

# Merge survival information with gene-level CNV status
a <- merge(
  surv1,
  gene_cnvs,
  by = "sample"
)

# Initialize list for contingency tables
four_tables_list <- list()

# Initialize Fisher test result table
fisher_results <- data.frame()

# Perform Fisher's exact test for each gene
for (gene in colnames(a)[2:(ncol(a) - 2)]) {
  
  # Extract gene CNV status and survival group
  gene_data <- a[, c("sample", gene, "surv.state")]
  
  # Define gain status
  gene_data$expression_status <- ifelse(
    gene_data[[gene]] == "gain",
    "gain",
    "nongain"
  )
  
  # Create contingency table
  contingency_table <- table(
    gene_data$expression_status,
    gene_data$surv.state
  )
  
  # Store contingency table
  four_tables_list[[gene]] <- contingency_table
  
  print(paste("Gene:", gene))
  print(contingency_table)
  
  # Skip genes without sufficient group levels
  if (nrow(contingency_table) < 2 || ncol(contingency_table) < 2) {
    next
  }
  
  # Fisher's exact test
  fisher_test <- fisher.test(contingency_table)
  
  # Save Fisher test result
  fisher_results <- rbind(
    fisher_results,
    data.frame(
      gene = gene,
      p_value = fisher_test$p.value,
      odds_ratio = fisher_test$estimate,
      conf_int_lower = fisher_test$conf.int[1],
      conf_int_upper = fisher_test$conf.int[2]
    )
  )
}

# Check Fisher test results
head(fisher_results)

# Print all contingency tables
for (gene in names(four_tables_list)) {
  cat("Contingency table:", gene, "\n")
  print(four_tables_list[[gene]])
  cat("\n")
}

################################################################################
# Save Results
################################################################################

write.table(
  fisher_results,
  "fisher_results.csv",
  sep = ",",
  row.names = TRUE,
  quote = FALSE
)

write.table(
  diffcnv,
  "diffcnv657_all.csv",
  sep = ",",
  row.names = TRUE,
  quote = FALSE
)

write.table(
  significant_genes,
  "diffcnv267_pvalue_0.05.csv",
  sep = ",",
  row.names = TRUE,
  quote = FALSE
)
#------------------------------------------------------------------------------------
################################################################################
# CNV Burden Calculation and Lollipop Plot for Selected Genes
################################################################################

# Extract CNV matrix of significant genes
cnv1 <- cnv[significant_genes$gene, ]

# Transpose to sample-by-gene format
cnv1 <- as.data.frame(t(cnv1))

# Add group information
cnv1$Group <- c(group_short, group_long)

# Calculate CNV burden for each sample
result <- data.frame(
  Group = cnv1$Group,
  CNV = apply(cnv1[, -ncol(cnv1)], 1, function(x) sum(x != 0)),
  CNV_amp = apply(cnv1[, -ncol(cnv1)], 1, function(x) sum(x == 1)),
  CNV_del = apply(cnv1[, -ncol(cnv1)], 1, function(x) sum(x == -1))
)

# Check result
head(result)

#------------------------------------------------------------------------------------
# Lollipop plot of selected genes
# This plot shows the top genes ranked by P value and known PDAC driver genes

library(tidyverse)
library(dplyr)
library(ggplot2)

# Candidate gene sets
# my_gene <- c(
#   "LRMP", "CASC1", "ETFRF1", "KRAS", "BCAT1",
#   "C12orf77", "LINC00477", "LOC101928471",
#   "LOC645177", "ARNTL2"
# )

# my_gene <- c(
#   "YEATS4", "CDKN1B", "USP15", "SMARCC2",
#   "NABP2", "TIMELESS", "SLC38A2"
# )

# Selected gene
my_gene <- c("CCT2")

# Extract CNV values of selected genes
# Use either long- or short-survival group as needed
cnv_ <- cnv_long[my_gene, ]
cnv_ <- cnv_short[my_gene, ]

# Convert to long format
cnv_df <- as.data.frame(t(cnv_)) %>%
  rownames_to_column("Sample")

cnv_df1 <- gather(
  cnv_df,
  key = "Gene",
  value = "CNV",
  2:2
)

# If multiple genes are selected, use:
# cnv_df1 <- gather(cnv_df, key = "Gene", value = "CNV", 2:8)

# Calculate the frequency of CNV alterations for each gene
cnv_summary <- cnv_df1 %>%
  filter(CNV != 0) %>%
  group_by(Gene, CNV) %>%
  summarise(
    Freq = n() / ncol(cnv) * 100,
    .groups = "drop"
  ) %>%
  mutate(
    CNV = ifelse(CNV > 0, "Amp", "Del")
  )

# Determine gene order by maximum alteration frequency
tmp <- cnv_summary %>%
  group_by(Gene) %>%
  summarise(
    max = max(Freq),
    .groups = "drop"
  ) %>%
  arrange(desc(max))

cnv_summary$Gene <- factor(
  cnv_summary$Gene,
  levels = tmp$Gene
)

#------------------------------------------------------------------------------------
# Plot lollipop chart

pdf("CCT2_long_lollipop_plot.pdf", width = 5, height = 4)

ggplot(cnv_summary, aes(x = Gene, y = Freq)) +
  geom_segment(
    aes(x = Gene, xend = Gene, y = 0, yend = Freq),
    color = "grey",
    linewidth = 3
  ) +
  geom_point(
    aes(color = CNV),
    size = 5
  ) +
  scale_color_manual(
    values = c(
      "Del" = "#2fa1dd",
      "Amp" = "#f87669"
    )
  ) +
  labs(
    y = "Frequency",
    x = "LTS"
  ) +
  scale_y_continuous(
    breaks = seq(0, 25, by = 10),
    limits = c(0, 25)
  ) +
  theme_minimal() +
  theme(
    panel.grid = element_blank(),
    axis.line = element_line(color = "black", size = 0.5),
    axis.ticks = element_line(color = "black"),
    axis.text.x = element_text(angle = 45, hjust = 1)
  )

dev.off()
################################################################################
# OncoPrint of Chr12 CNV Alterations in the Long-Survival Group
################################################################################

setwd("***")

rm(list = ls())

library(ggplot2)
library(data.table)
library(tidyr)
library(dplyr)
library(ComplexHeatmap)
library(circlize)

################################################################################
# Load GISTIC2.0 Gene-Level CNV Results
################################################################################

# Read GISTIC2.0 thresholded gene-level CNV file
GISTIC <- read.table(
  "all_thresholded.by_genes.txt",
  sep = "\t",
  header = TRUE,
  check.names = FALSE,
  stringsAsFactors = FALSE
)

# Set gene symbols as row names
row.names(GISTIC) <- GISTIC$Gene.Symbol

# Remove annotation columns except Cytoband
GISTIC <- GISTIC[, -c(1:2)]

################################################################################
# Convert GISTIC Matrix to Long Format
################################################################################

tmp_df <- pivot_longer(
  data = GISTIC,
  cols = !Cytoband,
  names_to = "Sample",
  values_to = "GISTIC"
)

tmp_df <- as.data.frame(tmp_df)

# Define target Chr12 cytobands to retain
bands_to_keep <- c(
  "12q13.13", "12p12.1", "12q12", "12q13.12", "12p12.3",
  "12q14.1", "12p11.1", "12q13.11", "12p11.21", "12q13.3",
  "12p13.1", "12p11.23", "12q21.1", "12q14.2",
  "12p13.2", "12q15", "12q13.2", "12q14.3",
  "12p11.22", "12p12.2"
)

# Keep only selected cytobands
tmp_df <- tmp_df[tmp_df$Cytoband %in% bands_to_keep, ]

head(tmp_df)

################################################################################
# Define CNV Alteration Types
################################################################################

tmp_df <- tmp_df %>%
  mutate(
    type = case_when(
      GISTIC == 2  ~ "amp",
      GISTIC == 1  ~ "amp",
      GISTIC == 0  ~ "",
      GISTIC == -1 ~ "del",
      TRUE         ~ "del"
    )
  )

# Rename columns to match OncoPrint-style input format
colnames(tmp_df) <- c(
  "Hugo_Symbol",
  "Tumor_Sample_Barcode",
  "Cutoff",
  "Variant_Classification"
)

################################################################################
# Convert Long Format into Gene-by-Sample Matrix
################################################################################

SNV <- reshape2::dcast(
  tmp_df,
  Hugo_Symbol ~ Tumor_Sample_Barcode,
  value.var = "Variant_Classification",
  fun.aggregate = function(x) {
    paste(x, collapse = "&", sep = "&")
  }
)

SNV <- as.data.frame(SNV)

rownames(SNV) <- SNV$Hugo_Symbol
SNV <- SNV[, -1]

# If multiple CNV events are mapped to the same gene/sample,
# define the final event type by majority rule
SNV <- apply(
  SNV,
  1:2,
  function(x) {
    
    alteration_types <- unlist(strsplit(x, "&"))
    
    amp_count <- sum(grepl("amp", alteration_types))
    del_count <- sum(grepl("del", alteration_types))
    total_count <- length(alteration_types)
    
    if (amp_count / total_count > 0.5) {
      return("amp")
    } else if (del_count / total_count > 0.5) {
      return("del")
    } else {
      return(" ")
    }
  }
)

SNV <- as.data.frame(SNV)

################################################################################
# Sort Genes by Alteration Frequency
################################################################################

percentage <- rowSums(SNV != "")
percentage <- percentage[order(percentage, decreasing = TRUE)]

SNV <- SNV[names(percentage), colnames(SNV)]

# Check alteration types
mygene_new <- as.matrix(SNV)
dim(mygene_new) <- c(ncol(SNV) * nrow(SNV), 1)
unique(mygene_new)

################################################################################
# Plot CNV OncoPrint
################################################################################

# Define alteration colors
vc_cols <- c(
  del = "#99CCFF",
  amp = "#FF9999"
)

# Define graphical elements for each alteration type
alter_fun <- list(
  background = alter_graphic("rect", fill = "grey80"),
  del = alter_graphic("rect", fill = vc_cols["del"]),
  amp = alter_graphic("rect", fill = vc_cols["amp"])
)

# Save OncoPrint as PDF
pdf("OncoPrint_long.pdf", width = 12, height = 14)

oncoPrint(
  SNV,
  alter_fun = alter_fun,
  alter_fun_is_vectorized = FALSE,
  col = vc_cols,
  na_col = "white",
  show_row_names = TRUE,
  show_column_names = FALSE,
  column_names_gp = gpar(fontsize = 8),
  row_names_gp = gpar(fontface = "italic", fontsize = 12),
  remove_empty_rows = TRUE,
  remove_empty_columns = TRUE,
  column_title = "Long group",
  heatmap_legend_param = list(title = "Alterations")
)

dev.off()

################################################################################
# Save Processed Long-Survival CNV Matrix
################################################################################

SNV_long <- SNV

saveRDS(
  SNV_long,
  file = "SNV_long.RDS"
)
#------------------------------------------------------------------------------------
################################################################################
# OncoPrint of Chr12 CNV Alterations in the Short-Survival Group
################################################################################

setwd("***")

rm(list = ls())

library(ggplot2)
library(data.table)
library(tidyr)
library(dplyr)
library(ComplexHeatmap)
library(circlize)

################################################################################
# Load GISTIC2.0 Gene-Level CNV Results
################################################################################

# Read GISTIC2.0 thresholded gene-level CNV file
GISTIC <- read.table(
  "all_thresholded.by_genes.txt",
  sep = "\t",
  header = TRUE,
  check.names = FALSE,
  stringsAsFactors = FALSE
)

# Set gene symbols as row names
row.names(GISTIC) <- GISTIC$Gene.Symbol

# Remove annotation columns except Cytoband
GISTIC <- GISTIC[, -c(1:2)]

################################################################################
# Convert GISTIC Matrix to Long Format
################################################################################

tmp_df <- pivot_longer(
  data = GISTIC,
  cols = !Cytoband,
  names_to = "Sample",
  values_to = "GISTIC"
)

tmp_df <- as.data.frame(tmp_df)

# Define target Chr12 cytobands to retain
bands_to_keep <- c(
  "12q13.13", "12p12.1", "12q12", "12q13.12", "12p12.3",
  "12q14.1", "12p11.1", "12q13.11", "12p11.21", "12q13.3",
  "12p13.1", "12p11.23", "12q21.1", "12q14.2",
  "12p13.2", "12q15", "12q13.2", "12q14.3",
  "12p11.22", "12p12.2"
)

# Keep only selected cytobands
tmp_df <- tmp_df[tmp_df$Cytoband %in% bands_to_keep, ]

head(tmp_df)

################################################################################
# Define CNV Alteration Types
################################################################################

tmp_df <- tmp_df %>%
  mutate(
    type = case_when(
      GISTIC == 2  ~ "amp",
      GISTIC == 1  ~ "amp",
      GISTIC == 0  ~ "",
      GISTIC == -1 ~ "del",
      TRUE         ~ "del"
    )
  )

# Rename columns to match OncoPrint-style input format
colnames(tmp_df) <- c(
  "Hugo_Symbol",
  "Tumor_Sample_Barcode",
  "Cutoff",
  "Variant_Classification"
)

################################################################################
# Convert Long Format into Gene-by-Sample Matrix
################################################################################

SNV <- reshape2::dcast(
  tmp_df,
  Hugo_Symbol ~ Tumor_Sample_Barcode,
  value.var = "Variant_Classification",
  fun.aggregate = function(x) {
    paste(x, collapse = "&", sep = "&")
  }
)

SNV <- as.data.frame(SNV)

rownames(SNV) <- SNV$Hugo_Symbol
SNV <- SNV[, -1]

# If multiple CNV events are mapped to the same gene/sample,
# define the final event type by majority rule
SNV <- apply(
  SNV,
  1:2,
  function(x) {
    
    alteration_types <- unlist(strsplit(x, "&"))
    
    amp_count <- sum(grepl("amp", alteration_types))
    del_count <- sum(grepl("del", alteration_types))
    total_count <- length(alteration_types)
    
    if (amp_count / total_count > 0.5) {
      return("amp")
    } else if (del_count / total_count > 0.5) {
      return("del")
    } else {
      return(" ")
    }
  }
)

SNV <- as.data.frame(SNV)

################################################################################
# Sort Genes by Alteration Frequency
################################################################################

percentage <- rowSums(SNV != "")
percentage <- percentage[order(percentage, decreasing = TRUE)]

SNV <- SNV[names(percentage), colnames(SNV)]

# Check alteration types
mygene_new <- as.matrix(SNV)
dim(mygene_new) <- c(ncol(SNV) * nrow(SNV), 1)
unique(mygene_new)

################################################################################
# Plot CNV OncoPrint
################################################################################

# Define alteration colors
vc_cols <- c(
  del = "#99CCFF",
  amp = "#FF9999"
)

# Define graphical elements for each alteration type
alter_fun <- list(
  background = alter_graphic("rect", fill = "grey80"),
  del = alter_graphic("rect", fill = vc_cols["del"]),
  amp = alter_graphic("rect", fill = vc_cols["amp"])
)

# Save OncoPrint as PDF
pdf("OncoPrint_short.pdf", width = 12, height = 14)

oncoPrint(
  SNV,
  alter_fun = alter_fun,
  alter_fun_is_vectorized = FALSE,
  col = vc_cols,
  na_col = "white",
  show_row_names = TRUE,
  show_column_names = FALSE,
  column_names_gp = gpar(fontsize = 8),
  row_names_gp = gpar(fontface = "italic", fontsize = 12),
  remove_empty_rows = TRUE,
  remove_empty_columns = TRUE,
  column_title = "Short group",
  heatmap_legend_param = list(title = "Alterations")
)

dev.off()

################################################################################
# Save Processed Short-Survival CNV Matrix
################################################################################

SNV_short <- SNV

saveRDS(
  SNV_short,
  file = "SNV_short.RDS"
)


################################################################################
# Merge Long- and Short-Survival CNV OncoPrint Matrices
################################################################################

setwd("***")

rm(list = ls())

library(ComplexHeatmap)
library(circlize)

# Load processed CNV alteration matrices
SNV_long <- readRDS("SNV_long.RDS")
SNV_short <- readRDS("SNV_short.RDS")

# Create sample group annotations
Group_long <- data.frame(
  row.names = colnames(SNV_long),
  group = rep("long", ncol(SNV_long))
)

Group_short <- data.frame(
  row.names = colnames(SNV_short),
  group = rep("short", ncol(SNV_short))
)

# Merge long- and short-survival CNV matrices
SNV_merge <- as.data.frame(
  cbind(SNV_long, SNV_short)
)

# Merge group annotations
Group_merge <- as.data.frame(
  rbind(Group_long, Group_short)
)

# Check whether sample order is consistent
identical(colnames(SNV_merge), rownames(Group_merge))

# Set group order
Group_merge$group <- factor(
  Group_merge$group,
  levels = c("long", "short"),
  labels = c("long", "short")
)

# Define group annotation colors
col_list <- list(
  group = c(
    "long" = "#8ed4c8",
    "short" = "#e58cb0"
  )
)

# Create bottom annotation
bottom_annotation <- HeatmapAnnotation(
  group = Group_merge$group,
  gap = unit(0, "points"),
  border = TRUE,
  annotation_name_side = "left",
  annotation_name_gp = gpar(fontsize = 12),
  show_legend = TRUE,
  col = col_list
)

################################################################################
# Define CNV Alteration Colors and Graphic Elements
################################################################################

# Define alteration colors
vc_cols <- c(
  del = "#99CCFF",
  amp = "#FF9999"
)

# Define graphical elements for OncoPrint
alter_fun <- list(
  background = alter_graphic("rect", fill = "grey80"),
  del = alter_graphic("rect", fill = vc_cols["del"]),
  amp = alter_graphic("rect", fill = vc_cols["amp"])
)

################################################################################
# Plot Merged CNV OncoPrint
################################################################################

pdf("OncoPrint_merged.pdf", width = 8, height = 7)

p <- oncoPrint(
  SNV_merge,
  alter_fun = alter_fun,
  alter_fun_is_vectorized = FALSE,
  col = vc_cols,
  na_col = "white",
  column_split = Group_merge$group,
  show_row_names = TRUE,
  show_column_names = FALSE,
  border = TRUE,
  bottom_annotation = bottom_annotation,
  remove_empty_rows = TRUE,
  remove_empty_columns = FALSE,
  row_names_side = "left",
  row_names_gp = gpar(fontface = "italic", fontsize = 12),
  column_names_gp = gpar(fontsize = 6),
  pct_gp = gpar(fontsize = 12),
  pct_side = "right",
  show_heatmap_legend = TRUE
)

draw(p)

dev.off()

################################################################################
# CNV Direction Annotation and CNV-Expression Correlation Analysis
################################################################################

# Define a function to infer CNV alteration direction between short- and long-survival groups
get_cnv_direction <- function(short, long) {
  
  amp_short <- rowSums(short == 1) / ncol(short)
  amp_long <- rowSums(long == 1) / ncol(long)
  
  del_short <- rowSums(short == -1) / ncol(short)
  del_long <- rowSums(long == -1) / ncol(long)
  
  direction <- rep("neutral", nrow(short))
  
  # Identify genes preferentially amplified in the short-survival group
  direction[amp_short - amp_long > 0.1] <- "gain_in_short"
  
  # Identify genes preferentially amplified in the long-survival group
  direction[amp_long - amp_short > 0.1] <- "gain_in_long"
  
  # Identify genes preferentially deleted in the short-survival group
  # Deletion direction is assigned only when no amplification direction is detected
  direction[
    (del_short - del_long > 0.1) & direction == "neutral"
  ] <- "loss_in_short"
  
  # Identify genes preferentially deleted in the long-survival group
  direction[
    (del_long - del_short > 0.1) & direction == "neutral"
  ] <- "loss_in_long"
  
  return(direction)
}

# Get CNV direction labels
direction_labels <- get_cnv_direction(cnv_short, cnv_long)

# Add direction labels to differential CNV results
diffcnv$Direction <- direction_labels

################################################################################
# CNV-Expression Correlation Analysis
################################################################################

# Initialize result vectors
gene_names <- rownames(all_cnv_ordered)

cor_values <- numeric(length(gene_names))
p_values <- numeric(length(gene_names))

# Calculate Pearson correlation between CNV and expression for each gene
for (i in seq_along(gene_names)) {
  
  gene <- gene_names[i]
  
  cnv <- as.numeric(all_cnv_ordered[gene, ])
  expr <- as.numeric(exp_ordered[gene, ])
  
  # Skip genes with zero variance in either CNV or expression
  if (sd(cnv) == 0 || sd(expr) == 0) {
    cor_values[i] <- NA
    p_values[i] <- NA
    next
  }
  
  # Pearson correlation test
  cor_test <- cor.test(
    cnv,
    expr,
    method = "pearson"
  )
  
  cor_values[i] <- cor_test$estimate
  p_values[i] <- cor_test$p.value
}

# Build correlation result table
cnv_expr_correlation <- data.frame(
  Gene = gene_names,
  Correlation = cor_values,
  P_Value = p_values
)

# Check non-missing results
head(na.omit(cnv_expr_correlation))

# Select genes with significant positive CNV-expression correlation
sig_corr_genes <- cnv_expr_correlation[
  cnv_expr_correlation$P_Value < 0.05 &
    cnv_expr_correlation$Correlation > 0.3,
]

sig_corr_genes <- na.omit(sig_corr_genes)

################################################################################
# Scatter Plot: CCT2 CNV vs Expression
################################################################################

library(ggpubr)

# Extract CCT2 expression and CNV values
cct2_expr <- as.numeric(exp_ordered["CCT2", ])
cct2_cnv <- as.numeric(all_cnv_ordered["CCT2", ])

# Prepare plotting data
df <- data.frame(
  CNV = cct2_cnv,
  Expression = cct2_expr
)

pdf("CCT2_CNV_expression_correlation.pdf", width = 4, height = 4)

ggscatter(
  df,
  x = "CNV",
  y = "Expression",
  fill = "#bc97ff",
  shape = 21,
  alpha = 0.3,
  size = 2,
  add = "reg.line",
  add.params = list(
    color = "#bc97ff",
    fill = "lightgray"
  ),
  conf.int = TRUE,
  xlab = "CNV",
  ylab = "Expression",
  title = "CCT2: CNV vs Expression"
) +
  theme_bw() +
  theme(
    panel.grid.major = element_blank(),
    panel.grid.minor = element_blank(),
    plot.title = element_text(hjust = 0.5, size = 15),
    axis.title.x = element_text(size = 12),
    axis.title.y = element_text(size = 12),
    axis.text.x = element_text(size = 12),
    axis.text.y = element_text(size = 12)
  ) +
  stat_cor(method = "pearson")

dev.off()

################################################################################
# Save CNV-Expression Correlation Results
################################################################################

# Extract KRAS expression if needed
kras_expression <- exp_ordered["KRAS", ]

# Save all CNV-expression correlation results
write.table(
  cnv_expr_correlation,
  "cnv_expr_correlation.tsv",
  col.names = TRUE,
  row.names = FALSE,
  quote = FALSE,
  sep = "\t"
)

# Save significant positively correlated genes
write.table(
  sig_corr_genes,
  "cnv_expr_correlation0.3_p0.05.tsv",
  col.names = TRUE,
  row.names = FALSE,
  quote = FALSE,
  sep = "\t"
)


################################################################################
# Survival Analysis of CNV-Expression Correlated Genes
################################################################################

# Combine CNV matrices from short- and long-survival groups
all_thr <- cbind(cnv_short, cnv_long)

# Extract CNV data of significant CNV-expression correlated genes
sig <- all_thr[sig_corr_genes$Gene, ]

# Transpose to sample-by-gene format
sig <- as.data.frame(t(sig))

# Convert CNV values into amplification status
# CNV > 0: amplified
# CNV <= 0: intact
sig1 <- apply(
  sig,
  2,
  function(x) {
    ifelse(x > 0, "amp", "intact")
  }
)

sig1 <- as.data.frame(sig1)

library(tibble)

# Add sample ID column
sig1 <- rownames_to_column(
  sig1,
  var = "sample"
)

# Load survival data
surv <- read.table(
  "TCGA-PAAD.stage2.survival.tsv",
  header = TRUE,
  stringsAsFactors = FALSE,
  sep = "\t"
)

# Merge survival data with gene-level CNV status
all <- merge(
  surv,
  sig1,
  by = "sample"
)

# Save merged survival and CNV status table
write.csv(
  all,
  "120sig_gene_surv.csv",
  row.names = FALSE
)

################################################################################
# Batch Survival Analysis for All Candidate Genes
################################################################################

library(survival)
library(survminer)

# Get gene columns
genes <- names(all)[8:ncol(all)]

# Initialize result table
results <- data.frame(
  Gene = character(),
  P_Value = numeric(),
  stringsAsFactors = FALSE
)

# Run survival analysis for each gene
for (gene in genes) {
  
  # Define gene amplification status
  gene_status <- factor(
    all[[gene]],
    levels = c("intact", "amp")
  )
  
  # Check sample counts in each group
  group_counts <- table(gene_status)
  cat(gene, ": Counts for intact and amp - ", group_counts, "\n")
  
  # Skip genes with only one group
  if (length(group_counts) < 2 || any(group_counts == 0)) {
    results <- rbind(
      results,
      data.frame(Gene = gene, P_Value = NA)
    )
    next
  }
  
  # Fit Kaplan-Meier survival curves
  surv_fit <- survfit(
    Surv(OS.time.year, OS) ~ gene_status,
    data = all
  )
  
  # Plot survival curves
  ggsurvplot(
    surv_fit,
    data = all,
    pval = TRUE,
    main = paste("Survival Curves for", gene)
  )
  
  # Cox proportional hazards model
  cox_model <- coxph(
    Surv(OS.time.year, OS) ~ gene_status,
    data = all
  )
  
  # Extract Cox P value
  p_val <- summary(cox_model)$coefficients[, "Pr(>|z|)"]
  
  # Save result
  results <- rbind(
    results,
    data.frame(
      Gene = gene,
      P_Value = p_val
    )
  )
}

# Print survival analysis results
print(results)

# Save P values
write.table(
  results,
  "120_gene_survival_pvalues.tsv",
  col.names = TRUE,
  row.names = FALSE,
  quote = FALSE,
  sep = "\t"
)

################################################################################
# Kaplan-Meier Survival Analysis for PTGES3 Amplification
################################################################################

library(survival)
library(survminer)

# Check whether PTGES3 exists in the dataset
if (!"PTGES3" %in% colnames(all)) {
  stop("PTGES3 not found in the dataset!")
}

# Extract PTGES3 amplification status
gene_status <- factor(
  all$PTGES3,
  levels = c("intact", "amp")
)

# Create survival object
surv_object <- Surv(
  time = all$OS.time.year,
  event = all$OS
)

# Fit Kaplan-Meier survival curves
fit <- survfit(
  surv_object ~ gene_status,
  data = all
)

# Plot survival curve for PTGES3 amplification
ggsurvplot(
  fit,
  data = all,
  pval = TRUE,
  conf.int = TRUE,
  risk.table = TRUE,
  risk.table.col = "strata",
  legend.title = "PTGES3",
  legend.labs = c("nongain", "gain"),
  xlab = "Time (years)",
  ylab = "Survival probability",
  title = "PTGES3 gain vs PTGES3 nongain",
  palette = c("#0072B5", "#E64B35"),
  ggtheme = theme_bw()
)

dev.off()
#----------------------------------------------------------------------------
################################################################################
# Expression Comparison Between CNV-Intact and CNV-Amplified Groups
################################################################################

# Extract expression matrix of significant CNV-expression correlated genes
sig.gene.exp <- exp_ordered[sig_corr_genes$Gene, ]

library(tidyverse)
library(ggpubr)

################################################################################
# Prepare Expression and CNV Group Data
################################################################################

# Convert expression matrix from wide format to long format
exp_df <- sig.gene.exp %>%
  rownames_to_column("Gene") %>%
  pivot_longer(
    -Gene,
    names_to = "Sample",
    values_to = "Expression"
  )

# Convert CNV status table to long format
group_df <- sig1 %>%
  pivot_longer(
    -sample,
    names_to = "Gene",
    values_to = "CNV_Group"
  )

# Merge expression data with CNV group information
merge_df <- left_join(
  exp_df,
  group_df,
  by = c("Gene", "Sample" = "sample")
)

# Set CNV group order
merge_df$CNV_Group <- factor(
  merge_df$CNV_Group,
  levels = c("intact", "amp")
)

################################################################################
# Identify Genes with Significant Expression Differences
################################################################################

# Calculate Wilcoxon rank-sum test P values for each gene
p_values <- merge_df %>%
  group_by(Gene) %>%
  summarise(
    p_value = wilcox.test(Expression ~ CNV_Group)$p.value,
    .groups = "drop"
  )

# Select genes with P value < 0.05
sig_genes <- p_values %>%
  filter(p_value < 0.05) %>%
  pull(Gene)

# Keep significant genes for plotting
merge_df_filtered <- merge_df %>%
  filter(Gene %in% sig_genes)

################################################################################
# Plot Expression Differences Between CNV Groups
################################################################################

ggplot(
  merge_df_filtered,
  aes(x = Gene, y = Expression, fill = CNV_Group)
) +
  geom_boxplot(
    outlier.shape = 21,
    outlier.fill = "black",
    outlier.size = 1,
    width = 0.5
  ) +
  stat_compare_means(
    aes(group = CNV_Group),
    label = "p.signif",
    method = "wilcox.test"
  ) +
  scale_fill_manual(
    values = c(
      "intact" = "#46A2D9",
      "amp" = "#E06666"
    )
  ) +
  labs(
    x = "Gene",
    y = "Expression",
    fill = "CNV Group"
  ) +
  theme_minimal() +
  theme(
    axis.text.x = element_text(
      angle = 45,
      hjust = 1,
      size = 12
    ),
    axis.text.y = element_text(size = 12),
    axis.title = element_text(size = 14, face = "bold"),
    legend.position = "top",
    panel.grid.major = element_line(color = "grey80"),
    panel.grid.minor = element_line(
      color = "grey90",
      linetype = "dotted"
    ),
    panel.border = element_rect(
      color = "black",
      fill = NA,
      linewidth = 1
    )
  )

dev.off()