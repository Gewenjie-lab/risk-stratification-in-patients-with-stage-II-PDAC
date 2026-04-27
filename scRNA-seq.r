################################################################################
# Single-Cell RNA-seq Data Integration Using Seurat and Harmony
################################################################################

library(Seurat)
library(tidyverse)

setwd("***")

################################################################################
# Step 1: Load Seurat Objects
################################################################################

hd <- readRDS("seurat_CRA001160_hd.rds")
primary_nm <- readRDS("seurat_CRA001160_primary_nm.rds")
primary_hm <- readRDS("seurat_OMIX002487_primary_hm.rds")
hm <- readRDS("seurat_OMIX002487_hm.rds")

# Modify sample names in the hm dataset by adding the suffix "_M"
hm@meta.data$orig.ident <- paste0(hm@meta.data$orig.ident, "_M")

# Select healthy donor samples
hd <- subset(
  hd,
  subset = orig.ident %in% c("N1", "N2", "N4", "N5", "N7", "N9")
)

table(hd$orig.ident)

# Select primary tumor samples from non-metastatic patients
primary_nm <- subset(
  primary_nm,
  subset = orig.ident %in% c("T17", "T18", "T19", "T21", "T22", "T24")
)

table(primary_nm$orig.ident)

################################################################################
# Step 2: Quality Control
################################################################################

rds_list <- list(
  hd = hd,
  primary_nm = primary_nm,
  primary_hm = primary_hm,
  hm = hm
)

for (i in names(rds_list)) {
  
  message("Processing: ", i)
  
  # Add sample information
  rds_list[[i]]$sample <- rds_list[[i]]$orig.ident
  
  # Calculate hemoglobin gene percentage
  rds_list[[i]] <- PercentageFeatureSet(
    rds_list[[i]],
    pattern = "^HBA|^HBB",
    col.name = "pHB"
  )
  
  # Calculate ribosomal gene percentage
  rds_list[[i]] <- PercentageFeatureSet(
    rds_list[[i]],
    pattern = "^RPS|^RPL",
    col.name = "pRP"
  )
  
  # Calculate mitochondrial gene percentage
  rds_list[[i]][["Percent.mt"]] <- PercentageFeatureSet(
    rds_list[[i]],
    pattern = "^MT-"
  )
  
  # Apply quality control filters
  rds_list[[i]] <- subset(
    rds_list[[i]],
    subset = nCount_RNA > 400 &
      nFeature_RNA > 500 &
      nFeature_RNA < 5000 &
      Percent.mt < 15
  )
}

################################################################################
# Step 3: Define Harmony Integration Function
################################################################################

harmony_analysis <- function(
    input_rds,
    input_assay = "RNA",
    input_resolution = 0.3
) {
  
  library(Seurat)
  library(harmony)
  
  # Merge multiple Seurat objects if input is a list
  if (is.list(input_rds)) {
    
    sample_list <- names(input_rds)
    
    for (i in seq_along(input_rds)) {
      input_rds[[i]]$sample <- sample_list[i]
    }
    
    seurat_obj <- merge(
      x = input_rds[[1]],
      y = input_rds[-1],
      add.cell.ids = sample_list
    )
    
  } else {
    
    seurat_obj <- input_rds
  }
  
  # Set default assay
  DefaultAssay(seurat_obj) <- input_assay
  
  # Normalize data and perform PCA using SCTransform
  seurat_obj <- seurat_obj |>
    SCTransform(
      assay = input_assay,
      verbose = FALSE
    ) |>
    RunPCA(verbose = FALSE)
  
  # Perform Harmony batch correction
  seurat_obj <- RunHarmony(
    object = seurat_obj,
    group.by.vars = "sample",
    assay.use = "SCT",
    plot_convergence = FALSE,
    project.dim = FALSE
  )
  
  # Dimensionality reduction and clustering
  seurat_obj <- seurat_obj |>
    RunUMAP(
      reduction = "harmony",
      dims = 1:30,
      verbose = FALSE
    ) |>
    RunTSNE(
      reduction = "harmony",
      dims = 1:30,
      verbose = FALSE
    ) |>
    FindNeighbors(
      reduction = "harmony",
      dims = 1:30
    ) |>
    FindClusters(
      resolution = input_resolution,
      verbose = TRUE
    )
  
  return(seurat_obj)
}

################################################################################
# Step 4: Run Harmony Integration
################################################################################

rds_all <- harmony_analysis(
  input_rds = rds_list,
  input_assay = "RNA",
  input_resolution = 0.3
)

################################################################################
# Step 5: Visualize Quality Control Metrics
################################################################################

pdf("vlnplot_qc.pdf", width = 12, height = 8)

VlnPlot(
  rds_all,
  features = c(
    "nFeature_RNA",
    "nCount_RNA",
    "Percent.mt",
    "pRP"
  ),
  group.by = "orig.ident",
  pt.size = 0,
  ncol = 2
)

dev.off()

################################################################################
# Step 6: Save Integrated Seurat Object
################################################################################

library(qs)

qsave(
  rds_all,
  "rds_all.24_samples.qs"
)

################################################################################
# Cell Type Annotation and Marker Gene Visualization
################################################################################

library(Seurat)
library(qs)
library(ggplot2)
library(ggpubr)

# Load annotated Seurat object
rds_all <- qread("rds_all.24_samples_celltype.qs")

################################################################################
# Define Marker Genes
################################################################################

markers <- c(
  # Epithelial cells
  "EPCAM", "CDH1", "MUC1", "KRT8",
  
  # Fibroblasts
  "COL1A1", "DCN",
  
  # Endothelial cells
  "VWF", "CDH5", "ENG",
  
  # T cells
  "CD3D", "CD3G",
  
  # NK cells
  "KLRF1", "KLRD1", "GNLY",
  
  # B cells
  "CD79A", "CD79B", "MS4A1",
  
  # Monocytes
  "CD14", "S100A12",
  
  # Macrophages
  "CD86", "CD68", "FCGR3A",
  
  # Neutrophils
  "FCGR3B",
  
  # Mast cells
  "MS4A2", "TPSAB1", "KIT"
)

################################################################################
# FeaturePlot of Marker Genes
################################################################################

p <- FeaturePlot(
  rds_all,
  features = markers,
  max.cutoff = 3,
  raster = TRUE,
  cols = c("grey88", "red"),
  reduction = "umap",
  combine = TRUE,
  ncol = 4
) & NoLegend()

ggsave(
  filename = "FeaturePlot_marker.pdf",
  plot = p,
  width = 16,
  height = ceiling(length(markers) / 4) * 4,
  units = "in",
  limitsize = FALSE
)

################################################################################
# UMAP Plot by Seurat Clusters
################################################################################

pdf("seurat_clusters.pdf", width = 9, height = 8)

DimPlot(
  rds_all,
  label = TRUE,
  group.by = "seurat_clusters"
)

dev.off()

################################################################################
# UMAP Plot by Sample Group
################################################################################

# Set sample group order
rds_all$sample <- factor(
  rds_all$sample,
  levels = c("hd", "primary_nm", "primary_hm", "hm")
)

levels(rds_all$sample)

# Define sample group colors
custom_colors <- c(
  "hd" = "#99ADFF",
  "primary_nm" = "#C77CFF",
  "primary_hm" = "#F89999",
  "hm" = "#ccff99"
)

pdf("seurat_samples.pdf", width = 9, height = 8)

DimPlot(
  rds_all,
  group.by = "sample"
) +
  scale_color_manual(values = custom_colors)

dev.off()

################################################################################
# Cell Type Annotation Based on Clusters
################################################################################

meta_supp <- data.frame(
  seurat_cluster = 0:(length(unique(rds_all$seurat_clusters)) - 1),
  celltype = NA
)

meta_supp[
  meta_supp$seurat_cluster %in% c(2, 1, 13, 19, 8, 9, 11, 16, 22),
  "celltype"
] <- "Epithelial"

meta_supp[
  meta_supp$seurat_cluster %in% c(10, 12),
  "celltype"
] <- "Fibroblast"

meta_supp[
  meta_supp$seurat_cluster %in% c(5),
  "celltype"
] <- "Endothelial"

meta_supp[
  meta_supp$seurat_cluster %in% c(0, 3, 20, 17, 18),
  "celltype"
] <- "T cell"

meta_supp[
  meta_supp$seurat_cluster %in% c(4),
  "celltype"
] <- "NK"

meta_supp[
  meta_supp$seurat_cluster %in% c(15, 21),
  "celltype"
] <- "B cell"

meta_supp[
  meta_supp$seurat_cluster %in% c(7),
  "celltype"
] <- "Monocyte"

meta_supp[
  meta_supp$seurat_cluster %in% c(6),
  "celltype"
] <- "Macrophage"

meta_supp[
  meta_supp$seurat_cluster %in% c(14),
  "celltype"
] <- "Neutrophil"

meta_supp[
  meta_supp$seurat_cluster %in% c(23),
  "celltype"
] <- "Mast Cell"

################################################################################
# Add Cell Type Annotation to Seurat Metadata
################################################################################

# Convert cluster IDs to numeric values
rds_all$seurat_clusters <- as.numeric(
  as.character(rds_all$seurat_clusters)
)

# Initialize cell type column
rds_all$celltype_major <- NA

# Assign cell type labels according to cluster annotation
for (i in 1:nrow(meta_supp)) {
  
  clust <- meta_supp$seurat_cluster[i]
  type <- meta_supp$celltype[i]
  
  rds_all$celltype_major[
    rds_all$seurat_clusters == clust
  ] <- type
}

# Check cell type distribution
table(rds_all$celltype_major)

# Set cell type as Seurat identity
Idents(rds_all) <- "celltype_major"

# Save annotated Seurat object
qsave(
  rds_all,
  "rds_all.24_samples_celltype.qs"
)

################################################################################
# UMAP Plot by Major Cell Type
################################################################################

pdf("celltype_umap.pdf", width = 9, height = 8)

DimPlot(
  rds_all,
  reduction = "umap",
  label = TRUE,
  repel = TRUE,
  group.by = "celltype_major",
  shuffle = TRUE
) &
  theme(aspect.ratio = 1)

dev.off()

################################################################################
# Dot Plot of Marker Genes
################################################################################

pdf("Dot_Plot.pdf", width = 12, height = 5)

DotPlot(
  rds_all,
  features = markers
) +
  RotatedAxis() +
  scale_y_discrete(
    limits = c(
      "Epithelial",
      "Fibroblast",
      "Endothelial",
      "T cell",
      "B cell",
      "NK",
      "Monocyte",
      "Macrophage",
      "Neutrophil",
      "Mast Cell"
    )
  ) +
  scale_color_gradient2(
    low = "#337AB7",
    mid = "white",
    high = "#E31812",
    midpoint = 0
  )

dev.off()

################################################################################
# Violin Plot of Marker Genes
################################################################################

pdf("Violin_Plot.pdf", width = 15, height = 5)

VlnPlot(
  rds_all,
  features = markers,
  stack = TRUE,
  sort = TRUE
) +
  theme(legend.position = "none")

dev.off()

################################################################################
# Violin Plot of Marker Genes by Cell Type
################################################################################

pdf("Violin_Plot_celltype.pdf", width = 15, height = 7)

VlnPlot(
  rds_all,
  features = markers,
  group.by = "celltype_major",
  stack = TRUE,
  sort = TRUE,
  pt.size = 0
) +
  theme(legend.position = "none")

dev.off()
#############################################################################
# CopyKAT CNV Inference for Epithelial Cells
#############################################################################

library(qs)
library(copykat)

# Load annotated Seurat object
rds_all <- qread("rds_all.24_samples_celltype.qs")

# Extract epithelial cells
epithelial_cells <- subset(
  rds_all,
  subset = celltype_major == "Epithelial"
)

# Check epithelial cell annotation
table(epithelial_cells@meta.data$celltype_major)

#############################################################################
# Split Epithelial Cells by Sample Group
#############################################################################

hd_cells <- subset(epithelial_cells, subset = sample == "hd")
primary_nm_cells <- subset(epithelial_cells, subset = sample == "primary_nm")
primary_hm_cells <- subset(epithelial_cells, subset = sample == "primary_hm")
hm_cells <- subset(epithelial_cells, subset = sample == "hm")

#############################################################################
# Extract Raw Count Matrices
#############################################################################

exp.rawdata_hd <- as.matrix(hd_cells@assays$RNA@counts)
exp.rawdata_primary_nm <- as.matrix(primary_nm_cells@assays$RNA@counts)
exp.rawdata_primary_hm <- as.matrix(primary_hm_cells@assays$RNA@counts)
exp.rawdata_hm <- as.matrix(hm_cells@assays$RNA@counts)

#############################################################################
# Run CopyKAT for Each Group
#############################################################################

copykat_hd <- copykat(
  rawmat = exp.rawdata_hd,
  id.type = "S",
  ngene.chr = 5,
  win.size = 25,
  KS.cut = 0.1,
  sam.name = "hd",
  distance = "euclidean",
  norm.cell.names = "",
  output.seg = "FALSE",
  plot.genes = "TRUE",
  genome = "hg20",
  n.cores = 15
)

copykat_primary_nm <- copykat(
  rawmat = exp.rawdata_primary_nm,
  id.type = "S",
  ngene.chr = 5,
  win.size = 25,
  KS.cut = 0.1,
  sam.name = "primary_nm",
  distance = "euclidean",
  norm.cell.names = "",
  output.seg = "FALSE",
  plot.genes = "TRUE",
  genome = "hg20",
  n.cores = 15
)

copykat_primary_hm <- copykat(
  rawmat = exp.rawdata_primary_hm,
  id.type = "S",
  ngene.chr = 5,
  win.size = 25,
  KS.cut = 0.1,
  sam.name = "primary_hm",
  distance = "euclidean",
  norm.cell.names = "",
  output.seg = "FALSE",
  plot.genes = "TRUE",
  genome = "hg20",
  n.cores = 15
)

copykat_hm <- copykat(
  rawmat = exp.rawdata_hm,
  id.type = "S",
  ngene.chr = 5,
  win.size = 25,
  KS.cut = 0.1,
  sam.name = "hm",
  distance = "euclidean",
  norm.cell.names = "",
  output.seg = "FALSE",
  plot.genes = "TRUE",
  genome = "hg20",
  n.cores = 15
)