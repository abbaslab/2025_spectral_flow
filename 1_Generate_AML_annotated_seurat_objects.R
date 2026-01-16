# Install required libraries ----
if (!requireNamespace("remotes", quietly = TRUE)) {
  install.packages("remotes")
}
remotes::install_github("paiva-s-lab/FlowCT")
remotes::install_github("immunogenomics/harmony")

if (!requireNamespace("BiocManager", quietly = TRUE)) {
  install.packages("BiocManager")
}
BiocManager::install(version = "3.19")

# Install Bioconductor and CRAN packages ----
required_packages <- c(
  "SummarizedExperiment", "ncdfFlow", "Seurat", "flowCore",
  "SingleCellExperiment", "flowAI", "IRanges", "FlowSOM",
  "ConsensusClusterPlus", "ggplot2", "patchwork", "clustree",
  "CellBench", "BiocStyle"
)

BiocManager::install(required_packages, update = TRUE, ask = FALSE)

# Load required libraries ----
library(FlowCT)
library(Seurat)
library(dplyr)
library(reshape)
library(ggplot2)
library(patchwork)
library(clustree)


# Set Working Directory ----
dir.create(file.path(dirname(rstudioapi::getActiveDocumentContext()$path), "results"))
setwd(file.path(dirname(rstudioapi::getActiveDocumentContext()$path), "results"))

### Metadata ----
filenames <- list.files(pattern = "fcs", path = "../fcs_files/living_exported")
md <- read.csv("../metadata_AML.csv")
rownames(md) <- md$filename
md <- type.convert(md, as.is = FALSE)

#Verify that all FCSs has the same marker names - if name inconsistencies are found, the option fix should be changed to T
unify.FCSheaders(directory = "../fcs_files/living_exported", pattern = "fcs", fix = F)

### SCE object generation ----
# arcsinh transformation by using a cofactor of 4000 for spectral flow. 
fcs <- fcs.SCE(directory = "../fcs_files/living_exported",
               pattern = "fcs", metadata = md, transf.cofactor = 4000)

# Marker names replacement and identification of group of markers for further analyses
marker.names(fcs)
new_names <- c("FSC-A", "FSC-H", "SSC-A", "SSC-H", "NKG2A", "HLADRDPDQ", "CD45", "CD71", "CD3", "CX3CR1", "CD119", "CD38", "CD94", "CD8", "CD33", "HLAE", "CD45RO", "CD16", "CD4", "CD56", "CD74", "HLAABC", "CD117", "CD49f", "CD13", "GPR56", "CD90", "CD14", "CD34", "CD123", "CD64", "CLIP", "CD45RA", "CD11c", "CD19", "CD11b")           
fcs <- marker.names(fcs, new.names = new_names)

## markers selection
surface_markers <- c("NKG2A", "HLADRDPDQ", "CD45", "CD71", "CD3", "CX3CR1", "CD119", "CD38", "CD94", "CD8", "CD33", "HLAE", "CD45RO", "CD16", "CD4", "CD56", "CD74", "HLAABC", "CD117", "CD49f", "CD13", "GPR56", "CD90", "CD14", "CD34", "CD123", "CD64", "CLIP", "CD45RA", "CD11c", "CD19", "CD11b")
physical_markers <- c("FSC-A", "FSC-H", "SSC-A", "SSC-H")

## exclude samples with low quality
poor_quality_samples <- unique(c(names(table(fcs$sample_id)[table(fcs$sample_id) < 1000])))
fcs <- fcs[,!fcs$sample_id %in% poor_quality_samples]

### Automatic quality control and doublet removal # with return.fcs = T, high QC FCS will be saved in a separate folder
fcs <- qc.and.removeDoublets(fcs, physical.markers = physical_markers, return.fcs = F)


# Seurat ----
# convert the object from FlowCT singleCellExperiment to seurat object
fcs10k <- sub.samples(fcs.SCE = fcs, subsampling = 10000)
fcs10k.seurat <- as.Seurat(fcs10k, counts = "raw", data = "transformed")
fcs10k.seurat <- ScaleData(fcs10k.seurat, features = rownames(fcs10k.seurat))
fcs10k.seurat <- FindVariableFeatures(fcs10k.seurat)
fcs10k.seurat <- RunPCA(fcs10k.seurat, assay = "originalexp", features = c(surface_markers), approx = FALSE)

fcs10k.seurat$sample_id <- factor(fcs10k.seurat$sample_id, levels = unique(fcs10k.seurat$sample_id))
fcs10k.seurat$patient_id <- factor(fcs10k.seurat$patient_id, levels = unique(fcs10k.seurat$patient_id))
fcs10k.seurat$disease_id <- factor(fcs10k.seurat$disease_id, levels = c("HD", "AML"))
fcs10k.seurat$disease_state <- factor(fcs10k.seurat$disease_state, levels = c("Healthy", "NewDx", "Remission", "RelRef"))

## Harmony PCA correction ----
fcs10k.seurat <- harmony::RunHarmony(fcs10k.seurat, 
                                group.by.vars = c("sample_id"), 
                                reduction = "pca", assay.use = "originalexp",
                                reduction.save = "harmony")

## Harmony expression correction ----
harmony_param <- harmony::HarmonyMatrix(data_mat = as.matrix(fcs10k.seurat@assays$originalexp$data),
                                        meta_data = fcs10k.seurat@meta.data,
                                        vars_use = "sample_id",
                                        do_pca = FALSE)

fcs10k.seurat[["harmonizedexp"]] <- CreateAssayObject(data = (t(harmony_param)))
fcs10k.seurat <- UpdateSeuratObject(fcs10k.seurat)

## Dimensionality reduction ----
### umap ----
fcs10k.seurat <- RunUMAP(fcs10k.seurat, reduction = "harmony", assay = "harmonizedexp", dims = 1:10,
                          reduction.name = "umap_harmony")

## Clustering ----
fcs10k.seurat <- FindNeighbors(fcs10k.seurat, dims = 1:10, reduction = "harmony")
res <- 0.2
fcs10k.seurat <- FindClusters(fcs10k.seurat, resolution = res, cluster.name = paste0("harmony_snn_res.", res))

## Clusters annotation ----
Idents(fcs10k.seurat) <- fcs10k.seurat$harmony_snn_res.0.2
new.cluster.ids <- c("Myeloid.CD34+",
                     "Myeloid.CD45.low",
                     "Lymphoid.CD4+T-cells",
                     "Myeloid.CD64+CD14+",
                     "Lymphoid.CD8+T-cells",
                     "Lymphoid.NK-cells",
                     "Lymphoid.B-cells")

names(new.cluster.ids) <- levels(fcs10k.seurat)
fcs10k.seurat <- RenameIdents(fcs10k.seurat, new.cluster.ids)
fcs10k.seurat$annotation <- Idents(fcs10k.seurat)

saveRDS(fcs10k.seurat, "fcs10k.seurat.rds")



# subset Myeloid -> recluster ----
Idents(fcs10k.seurat) <- fcs10k.seurat$annotation
fcs10k.seurat_myeloid <- subset(x = fcs10k.seurat, subset = harmony_snn_res.0.2 %in% 
                               c(0, 1, 3))

### Dimensionality reduction ----
fcs10k.seurat_myeloid <- RunPCA(fcs10k.seurat_myeloid, assay = "originalexp", approx = FALSE,
                                features = c("HLADRDPDQ", "CD45", "CD71", "CD38", "CD33","CD16", "CD90", "CD14", "CD34", "CD123", "CD64", "CD45RA", "CD11c", "CD11b"))
fcs10k.seurat_myeloid <- harmony::RunHarmony(fcs10k.seurat_myeloid, 
                                     group.by.vars = c("patient_id"), 
                                     reduction = "pca", assay.use = "originalexp",
                                     reduction.save = "harmony")
#### umap ----
fcs10k.seurat_myeloid <- RunUMAP(fcs10k.seurat_myeloid, reduction = "harmony", assay = "harmonizedexp", dims = 1:10,
                              reduction.name = "umap_harmony")

## Clustering ----
fcs10k.seurat_myeloid <- FindNeighbors(fcs10k.seurat_myeloid, dims = 1:5, reduction = "harmony")
res <- 0.3
fcs10k.seurat_myeloid <- FindClusters(fcs10k.seurat_myeloid, resolution = res, cluster.name = paste0("harmony_snn_res.", res))

## Clusters annotation ----
Idents(fcs10k.seurat_myeloid) <- fcs10k.seurat_myeloid$harmony_snn_res.0.3
new.cluster.ids <- c("CD34+",
                     "CD45_low",
                     "CD34+CD90+",
                     "CD64+",
                     "CD64+",
                     "CD71+",
                     "CD123+",
                     "CD38+")

names(new.cluster.ids) <- levels(fcs10k.seurat_myeloid)
fcs10k.seurat_myeloid <- RenameIdents(fcs10k.seurat_myeloid, new.cluster.ids)
fcs10k.seurat_myeloid$annotation <- Idents(fcs10k.seurat_myeloid)

saveRDS(fcs10k.seurat_myeloid, "./fcs10k.seurat_myeloid.rds")



## subset Lymphoid -> recluster ----
Idents(fcs10k.seurat)
fcs10k.seurat_lymphoid <- subset(x = fcs10k.seurat, subset = harmony_snn_res.0.2 %in% 
                                  c(2, 4, 5, 6))

### Dimensionality reduction ----
fcs10k.seurat_lymphoid <- RunPCA(fcs10k.seurat_lymphoid, assay = "originalexp", approx = FALSE,
                                features = c("NKG2A", "HLADRDPDQ", "CD3", "CX3CR1", "CD94", "CD8", "HLAE", "CD45RO", "CD16", "CD4", "CD56", "CD74", "CD49f", "GPR56", "CLIP", "CD45RA", "CD19"))
fcs10k.seurat_lymphoid <- harmony::RunHarmony(fcs10k.seurat_lymphoid, 
                                             group.by.vars = c("patient_id"), 
                                             reduction = "pca", assay.use = "originalexp",
                                             reduction.save = "harmony")
#### umap ----
fcs10k.seurat_lymphoid <- RunUMAP(fcs10k.seurat_lymphoid, reduction = "harmony", assay = "harmonizedexp", dims = 1:8,
                                 reduction.name = "umap_harmony")

## Clustering ----
fcs10k.seurat_lymphoid <- FindNeighbors(fcs10k.seurat_lymphoid, dims = 1:8, reduction = "harmony")
res <- 0.3
fcs10k.seurat_lymphoid <- FindClusters(fcs10k.seurat_lymphoid, resolution = res, cluster.name = paste0("harmony_snn_res.", res))

## Clusters annotation ----
Idents(fcs10k.seurat_lymphoid) <- fcs10k.seurat_lymphoid$harmony_snn_res.0.3
new.cluster.ids <- c("CD4+Tm",
                     "CD4+Tn",
                     "B-cells",
                     "CD8+Tn",
                     "NK-cells.CD56dim",
                     "NK-cells.CD56bright",
                     "CD8+Tm",
                     "T-cell.GPR56+")

names(new.cluster.ids) <- levels(fcs10k.seurat_lymphoid)
fcs10k.seurat_lymphoid <- RenameIdents(fcs10k.seurat_lymphoid, new.cluster.ids)
fcs10k.seurat_lymphoid$annotation <- Idents(fcs10k.seurat_lymphoid)

saveRDS(fcs10k.seurat_lymphoid, "./fcs10k.seurat_lymphoid.rds")


# Store final annotation ----
fcs10k.seurat <- readRDS("fcs10k.seurat.rds")
fcs10k.seurat_myeloid <- readRDS("./fcs10k.seurat_myeloid.rds")
fcs10k.seurat_lymphoid <- readRDS("./fcs10k.seurat_lymphoid.rds")

final_annotation <- c(fcs10k.seurat_myeloid$annotation, fcs10k.seurat_lymphoid$annotation)
table(names(final_annotation[names(fcs10k.seurat$annotation)]) == names(fcs10k.seurat$annotation))
fcs10k.seurat$annotation_final <- final_annotation[names(fcs10k.seurat$annotation)]
fcs10k.seurat$annotation_final <- factor(fcs10k.seurat$annotation_final, levels = c("CD4+Tm", "CD4+Tn", "CD8+Tn", "CD8+Tm", "T-cell.GPR56+", "B-cells", "NK-cells.CD56dim", "NK-cells.CD56bright", "CD34+", "CD34+CD90+", "CD45_low", "CD64+", "CD71+", "CD123+", "CD38+"))
saveRDS(fcs10k.seurat, "fcs10k.seurat.rds")
