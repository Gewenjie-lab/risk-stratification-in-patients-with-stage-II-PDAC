################################################################################
# ICGC PACA-AU/PACA-CA Data Preprocessing
################################################################################

setwd("***")

library(dplyr)

# Load clinical sample information
clinc <- read.table(
  "data_clinical_sample.txt",
  header = TRUE,
  sep = "\t",
  stringsAsFactors = FALSE,
  check.names = FALSE,
  quote = ""
)

# Load clinical patient information
surv <- read.table(
  "data_clinical_patient.txt",
  header = TRUE,
  sep = "\t",
  stringsAsFactors = FALSE,
  check.names = FALSE,
  quote = ""
)

# Load ICGC survival information
surv1 <- read.table(
  "surv.txt",
  header = TRUE,
  sep = "\t",
  stringsAsFactors = FALSE,
  check.names = FALSE,
  quote = ""
)

# Load CNV matrix
cnv <- read.table(
  "data_cna.txt",
  header = TRUE,
  sep = "\t",
  stringsAsFactors = FALSE,
  check.names = FALSE,
  quote = ""
)

# Load expression matrix
exp <- read.table(
  "data_mrna_seq_fpkm.txt",
  header = TRUE,
  sep = "\t",
  stringsAsFactors = FALSE,
  check.names = FALSE,
  quote = ""
)

################################################################################
# 1. Filter PDAC Tumor Samples
################################################################################

clinc_paca <- clinc %>%
  filter(
    PROJECT_CODE %in% c("PACA-AU", "PACA-CA"),
    SAMPLE_CLASS == "Tumor",
    ONCOTREE_CODE == "PAAD"
  )

# Check cancer type distribution
table(clinc_paca$ONCOTREE_CODE)

################################################################################
# 2. Extract PACA CNV and Expression Matrices
################################################################################

# Identify samples with CNV data
samples <- intersect(
  clinc_paca$SAMPLE_ID,
  colnames(cnv)
)

# Extract CNV matrix for PACA tumor samples
cnv_paca <- cnv[, c("Hugo_Symbol", samples)]

# Identify samples with expression data
Samples <- intersect(
  clinc_paca$SAMPLE_ID,
  colnames(exp)
)

# Extract expression matrix for PACA tumor samples
exp_paca <- exp[, c("Hugo_Symbol", Samples)]

# Identify samples with both CNV and expression data
common_samples_expr_cnv <- intersect(
  colnames(exp_paca),
  colnames(cnv_paca)
)

################################################################################
# 3. Prepare Survival Information
################################################################################

# Match patient IDs between clinical sample table and survival table
sample <- intersect(
  surv1$icgc_donor_id,
  clinc_paca$PATIENT_ID
)

length(sample)

# Extract survival records for matched PACA patients
surv1_paca <- surv1[
  surv1$icgc_donor_id %in% sample,
]

# Merge sample-level clinical information with survival information
dat <- clinc_paca %>%
  select(SAMPLE_ID, PATIENT_ID, STAGE) %>%
  left_join(
    surv1_paca,
    by = c("PATIENT_ID" = "icgc_donor_id")
  )

# Keep samples with CNV data
Samples <- intersect(
  dat$SAMPLE_ID,
  colnames(cnv_paca)
)

length(Samples)

surv_paca1 <- dat[
  dat$SAMPLE_ID %in% Samples,
]

# Create survival variables
# OS: 1 = death, 0 = alive
# OS.time is measured in days
surv_paca1 <- surv_paca1 %>%
  mutate(
    OS = ifelse(donor_vital_status == "deceased", 1, 0),
    OS.time = donor_survival_time,
    OS.time.month = OS.time / 30,
    OS.time.year = OS.time / 365
  )

# Optional: keep samples also present in cnv_common
f <- surv_paca1[
  surv_paca1$SAMPLE_ID %in% colnames(cnv_common),
]

################################################################################
# 4. Save Processed PACA Data
################################################################################

write.csv(
  surv_paca1,
  file = "surv_paca.csv",
  row.names = FALSE
)

write.csv(
  cnv_paca,
  file = "cnv_paca.csv",
  row.names = FALSE
)

write.csv(
  f,
  file = "common_surv_paca.csv",
  row.names = FALSE
)


################################################################################
# Match ICGC PACA CNV and Expression Samples
################################################################################

# Extract CNV sample IDs
cnv_samples <- colnames(cnv_paca)[-1]

# Extract expression sample IDs before "_"
exp_samples <- sub("_.*", "", colnames(exp4))

# Identify common samples between CNV and expression data
common_samples <- intersect(cnv_samples, exp_samples)

# Check number of common samples
length(common_samples)

# Extract common CNV samples
a <- cnv_paca[, c("Hugo_Symbol", common_samples)]

################################################################################
# Process ICGC PACA Expression Matrix
################################################################################

setwd("***")

library(stringr)
library(tidyverse)

# Load expression data
expAU <- data.table::fread("exp_seq.PACA-CA.tsv.gz")

dim(expAU)

# Check column names
col <- colnames(expAU)
col

# Extract required columns
exp1 <- expAU[, c(
  "icgc_specimen_id",
  "icgc_donor_id",
  "gene_id",
  "normalized_read_count",
  "raw_read_count"
)]

head(exp1)

# Combine specimen ID and donor ID to generate a unique sample ID
# One donor may have multiple tumor or adjacent normal specimens
exp2 <- tidyr::unite(
  exp1,
  "icgc_specimen_id _ icgc_donor_id",
  icgc_specimen_id,
  icgc_donor_id
)

colnames(exp2)[1] <- "sample_id"

head(exp2)

# Select raw counts or normalized expression values as needed
exp_r <- exp2[, -3]  # raw counts, suitable for differential expression analysis
exp_n <- exp2[, -4]  # normalized read count / RPKM

################################################################################
# Convert Long Expression Table to Wide Matrix
################################################################################

exp3 <- exp_n %>%
  group_by(sample_id) %>%
  mutate(id = 1:n()) %>%
  spread(sample_id, normalized_read_count) %>%
  select(-"id")

# Convert to data frame and set gene_id as row names
exp4 <- as.data.frame(exp3)

rownames(exp4) <- exp4$gene_id
exp4 <- exp4[, -1]

# Save preliminary expression matrix
exp_AU <- exp4

################################################################################
# Extract Common Samples Between CNV and Expression Matrices
################################################################################

# Extract CNV sample IDs
cnv_samples <- colnames(cnv_paca)[-1]

# Extract expression sample IDs before "_"
exp_samples <- sub("_.*", "", colnames(exp4))

# Identify common samples
common_samples <- intersect(cnv_samples, exp_samples)

# Check number of common samples
length(common_samples)

# Extract CNV matrix for common samples
cnv_common <- cnv_paca[, c("Hugo_Symbol", common_samples)]

# Identify matched expression columns
exp_idx <- sub("_.*", "", colnames(exp4)) %in% common_samples

# Extract expression matrix for common samples
exp_common <- exp4[, exp_idx]

# Add gene_id column
exp_common <- cbind(
  gene_id = rownames(exp_common),
  exp_common
)

################################################################################
# Prepare Gene Annotation for Protein-Coding Genes
################################################################################

library(rtracklayer)

# Load GTF annotation
gtf <- rtracklayer::import("gencode.v41lift37.annotation.gtf")
gtf <- as.data.frame(gtf)

# Extract gene_id, gene_type, and gene_name columns
gname <- subset(
  gtf,
  select = c(10:12)
)

head(gname)

# Remove duplicated Ensembl gene IDs
table(duplicated(gname$gene_id))

gname <- gname[!duplicated(gname$gene_id), ]

table(duplicated(gname$gene_id))

# Keep protein-coding genes only
mRNA <- c("protein_coding")

mRNA_list <- gname[
  gname$gene_type %in% mRNA,
]

head(mRNA_list)
dim(mRNA_list)

# Save protein-coding gene annotation list
save(
  mRNA_list,
  file = "gene_ID_list_37.Rdata"
)

################################################################################
# Save Matched CNV and Expression Data
################################################################################

write.csv(
  exp_common,
  file = "exp_common.csv",
  row.names = FALSE
)

write.csv(
  cnv_common,
  file = "cnv_common.csv",
  row.names = FALSE
)

