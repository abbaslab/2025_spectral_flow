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
filenames <- list.files(pattern = "fcs", path = "../fcs_files/CD3_exported")
md <- read.csv("../metadata_Tcells.csv")
rownames(md) <- md$filename
md <- type.convert(md, as.is = FALSE)

#Verify that all FCSs has the same marker names - if name inconsistencies are found, the option fix should be changed to T
unify.FCSheaders(directory = "../fcs_files/CD3_exported", pattern = "fcs", fix = F)

### SCE object generation ----
# arcsinh transformation by using a cofactor of 4000 for spectral flow. 
fcs <- fcs.SCE(directory = "../fcs_files/CD3_exported",
               pattern = "fcs", metadata = md, transf.cofactor = 4000)

# Marker names replacement and identification of group of markers for further analyses
marker.names(fcs)
new_names <- c("FSC-A", "FSC-H", "SSC-A", "SSC-H", "CD233", "CD27", "HLA-DR", "CD197", "CD127", "CD152", "CD366", "CD73", "CD185", "CD57", "TCR-Va7.2", "KLRG1", "CD279", "CD25", "CD39", "CD95", "TIGIT", "TCR-gd", "CD28", "CD244", "CD8", "CD45RA", "CD4")
fcs <- marker.names(fcs, new.names = new_names)

## markers selection
surface_markers <- c("CD233", "CD27", "HLA-DR", "CD197", "CD127", "CD152", "CD366", "CD73", "CD185", "CD57", "TCR-Va7.2", "KLRG1", "CD279", "CD25", "CD39", "CD95", "TIGIT", "TCR-gd", "CD28", "CD244", "CD8", "CD45RA", "CD4")
physical_markers <- c("FSC-A", "FSC-H", "SSC-A", "SSC-H")

## exclude samples with low quality
poor_quality_samples <- unique(c(names(table(fcs$sample_id)[table(fcs$sample_id) < 100])))
fcs <- fcs[,!fcs$sample_id %in% poor_quality_samples]

### Automatic quality control and doublet removal # with return.fcs = T, high QC FCS will be saved in a separate folder
fcs <- qc.and.removeDoublets(fcs, physical.markers = physical_markers, return.fcs = F)

# Seurat ----
# convert the object from FlowCT singleCellExperiment to seurat object
fcs10k <- sub.samples(fcs.SCE = fcs, subsampling = 10000)
fcs10k.seurat <- as.Seurat(fcs10k, counts = "raw", data = "transformed")
fcs10k.seurat <- ScaleData(fcs10k.seurat, features = rownames(fcs10k.seurat))
fcs10k.seurat <- FindVariableFeatures(fcs10k.seurat)
fcs10k.seurat <- RunPCA(fcs10k.seurat, assay = "originalexp",
                        features = c("TCR-Va7.2", "TCR-gd", "CD4", "CD8"),
                        approx = FALSE)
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
fcs10k.seurat <- RunUMAP(fcs10k.seurat, reduction = "harmony", assay = "harmonizedexp", dims = 1:4,
                         reduction.name = "umap_harmony")

## Clustering ----
fcs10k.seurat <- FindNeighbors(fcs10k.seurat, dims = 1:4, reduction = "harmony")
res <- 0.3
fcs10k.seurat <- FindClusters(fcs10k.seurat, resolution = res, cluster.name = paste0("harmony_snn_res.", res))

## Clusters annotation ----
Idents(fcs10k.seurat) <- fcs10k.seurat$harmony_snn_res.0.3
new.cluster.ids <- c("CD8+",
                     "CD4+",
                     "CD4+",
                     "CD8+",
                     "CD4+",
                     "CD4+",
                     "CD4+",
                     "CD4+",
                     "MAIT cells",
                     "gd-Tcells",
                     "DN-Tcells",
                     "DP-Tcells")

names(new.cluster.ids) <- levels(fcs10k.seurat)
fcs10k.seurat <- RenameIdents(fcs10k.seurat, new.cluster.ids)
fcs10k.seurat$annotation <- Idents(fcs10k.seurat)

saveRDS(fcs10k.seurat, "fcs10k.seurat_Tcells.rds")

# subset CD4 -> recluster ----
fcs10k.seurat_CD4 <- subset(x = fcs10k.seurat, subset = annotation %in%  c("CD4+"))

### Dimensionality reduction ----
CD_clustering_markers <- c("CD233", "CD27", "HLA-DR", "CD197", "CD127", "CD152", "CD366", "CD73", "CD185", "CD57", "KLRG1", "CD279", "CD25", "CD39", "CD95", "TIGIT", "CD28", "CD244", "CD45RA")
fcs10k.seurat_CD4 <- RunPCA(fcs10k.seurat_CD4, assay = "originalexp",
                        features = CD_clustering_markers,
                        approx = FALSE)

fcs10k.seurat_CD4 <- harmony::RunHarmony(fcs10k.seurat_CD4, 
                                     group.by.vars = c("patient_id"), 
                                     reduction = "pca", assay.use = "originalexp",
                                     reduction.save = "harmony")

harmony_param <- harmony::HarmonyMatrix(data_mat = as.matrix(fcs10k.seurat_CD4@assays$originalexp$data),
                                        meta_data = fcs10k.seurat_CD4@meta.data,
                                        vars_use = "patient_id",
                                        do_pca = FALSE)

fcs10k.seurat_CD4[["harmonizedexp"]] <- CreateAssayObject(data = (t(harmony_param)))
fcs10k.seurat_CD4 <- UpdateSeuratObject(fcs10k.seurat_CD4)

#### umap ----
fcs10k.seurat_CD4 <- RunUMAP(fcs10k.seurat_CD4, reduction = "harmony", assay = "harmonizedexp", dims = 1:5,
                              reduction.name = "umap_harmony")

###  clustering ----
fcs10k.seurat_CD4 <- FindNeighbors(fcs10k.seurat_CD4, dims = 1:5, reduction = "harmony")
res <- 0.6
fcs10k.seurat_CD4 <- FindClusters(fcs10k.seurat_CD4, resolution = res, cluster.name = paste0("harmony_snn_res.", res))

## Clusters annotation ----
Idents(fcs10k.seurat_CD4) <- fcs10k.seurat_CD4$harmony_snn_res.0.6
new.cluster.ids <- c("CD4+T.em",          # CD4+ Effector Memory T cells
                     "CD4+T.em",          # CD4+ Effector Memory T cells
                     "CD4+T.n",           # CD4+ Naive T cells
                     "CD4+T.n",           # CD4+ Naive T cells
                     "CD4+T.ex.int",      # CD4+ Intermediate Exhausted T cells
                     "CD4+T.em",          # CD4+ Effector Memory T cells
                     "CD4+T.Term/SenL",   # CD4+ Terminally Differentiated/Senescent T cells
                     "CD4+T.n",           # CD4+ Naive T cells
                     "CD4+T.ex",          # CD4+ Exhausted T cells
                     "CD4+T.cm",          # CD4+ Central Memory T cells
                     "CD4+T.n",           # CD4+ Naive T cells
                     "CD4+Treg"           # CD4+ Regulatory T cells
)

names(new.cluster.ids) <- levels(fcs10k.seurat_CD4)
fcs10k.seurat_CD4 <- RenameIdents(fcs10k.seurat_CD4, new.cluster.ids)
fcs10k.seurat_CD4$annotation <- Idents(fcs10k.seurat_CD4)

saveRDS(fcs10k.seurat_CD4, "./fcs10k.seurat_CD4.rds")


# subset CD8 -> recluster ----
fcs10k.seurat_CD8 <- subset(x = fcs10k.seurat, subset = annotation %in% c("CD8+"))

### Dimensionality reduction ----
CD_clustering_markers <- c("CD233", "CD27", "HLA-DR", "CD197", "CD127", "CD152", "CD366", "CD73", "CD185", "CD57", "KLRG1", "CD279", "CD25", "CD39", "CD95", "TIGIT", "CD28", "CD244", "CD45RA")
fcs10k.seurat_CD8 <- RunPCA(fcs10k.seurat_CD8, assay = "originalexp",
                            features = CD_clustering_markers,
                            approx = FALSE)

fcs10k.seurat_CD8 <- harmony::RunHarmony(fcs10k.seurat_CD8, 
                                         group.by.vars = c("patient_id"), 
                                         reduction = "pca", assay.use = "originalexp",
                                         reduction.save = "harmony")

harmony_param <- harmony::HarmonyMatrix(data_mat = as.matrix(fcs10k.seurat_CD8@assays$originalexp$data),
                                        meta_data = fcs10k.seurat_CD8@meta.data,
                                        vars_use = "patient_id",
                                        do_pca = FALSE)
fcs10k.seurat_CD8[["harmonizedexp"]] <- CreateAssayObject(data = (t(harmony_param)))
fcs10k.seurat_CD8 <- UpdateSeuratObject(fcs10k.seurat_CD8)

#### umap ----
fcs10k.seurat_CD8 <- RunUMAP(fcs10k.seurat_CD8, reduction = "harmony", assay = "harmonizedexp", dims = 1:10,
                             reduction.name = "umap_harmony")

### Clustering ----
fcs10k.seurat_CD8 <- FindNeighbors(fcs10k.seurat_CD8, dims = 1:10, reduction = "harmony")
res <- 0.9
fcs10k.seurat_CD8 <- FindClusters(fcs10k.seurat_CD8, resolution = res, cluster.name = paste0("harmony_snn_res.", res))

## Clusters annotation ----
Idents(fcs10k.seurat_CD8) <- fcs10k.seurat_CD8$harmony_snn_res.0.9
new.cluster.ids <- c("CD8+T.n",          # Naive T cells
                     "CD8+T.em",         # Effector Memory T cells
                     "CD8+T.ex",         # Exhausted T cells
                     "CD8+T.Term/SenL",  # Terminally differentiated or Senescent-like T cells
                     "CD8+T.TEff",       # Terminal Effector T cells
                     "CD8+T.ex.int",     # Intermediate Exhausted T cells
                     "CD8+T.Term/SenL",  # Terminally differentiated or Senescent-like T cells
                     "CD8+T.Term/SenL",  # Terminally differentiated or Senescent-like T cells
                     "CD8+T.em.CD73+",   # Effector Memory T cells
                     "CD8+T.TEMRA",      # Terminal Effector Memory T cells
                     "CD8+T.act",        # Activated T cells
                     "CD8+T.Term/SenL"  # Terminally differentiated or Senescent-like T cells
)

names(new.cluster.ids) <- levels(fcs10k.seurat_CD8)
fcs10k.seurat_CD8 <- RenameIdents(fcs10k.seurat_CD8, new.cluster.ids)
fcs10k.seurat_CD8$annotation <- Idents(fcs10k.seurat_CD8)

saveRDS(fcs10k.seurat_CD8, "./fcs10k.seurat_CD8.rds")


# Store final annotation ----
fcs10k.seurat <- readRDS("fcs10k.seurat_Tcells.rds")
fcs10k.seurat_CD4 <- readRDS("./fcs10k.seurat_CD4.rds")
fcs10k.seurat_CD8 <- readRDS("./fcs10k.seurat_CD8.rds")

final_annotation <- c(fcs10k.seurat_CD4$annotation,
                      fcs10k.seurat_CD8$annotation,
                      fcs10k.seurat$annotation[fcs10k.seurat$annotation %in% c("MAIT cells", "gd-Tcells", "DN-Tcells", "DP-Tcells")])
table(names(final_annotation[names(fcs10k.seurat$annotation)]) == names(fcs10k.seurat$annotation))
levels(final_annotation)
fcs10k.seurat$annotation_final <- final_annotation[names(fcs10k.seurat$annotation)]
table(unique(fcs10k.seurat$annotation_final) %in% c("CD4+T.n", "CD4+T.cm", "CD4+T.em", "CD4+T.ex.int", "CD4+T.ex", "CD4+T.Term/SenL", "CD4+Treg",
                                                    "CD8+T.n", "CD8+T.em", "CD8+T.em.CD73+", "CD8+T.TEff", "CD8+T.TEMRA", "CD8+T.ex.int", "CD8+T.ex", "CD8+T.Term/SenL", "CD8+T.act",
                                                    "MAIT cells", "gd-Tcells", "DN-Tcells", "DP-Tcells"))
fcs10k.seurat$annotation_final <- factor(fcs10k.seurat$annotation_final, levels = c("CD4+T.n", "CD4+T.cm", "CD4+T.em", "CD4+T.ex.int", "CD4+T.ex", "CD4+T.Term/SenL", "CD4+Treg",
                                                                                    "CD8+T.n", "CD8+T.em", "CD8+T.em.CD73+", "CD8+T.TEff", "CD8+T.TEMRA", "CD8+T.ex.int", "CD8+T.ex", "CD8+T.Term/SenL", "CD8+T.act",
                                                                                    "MAIT cells", "gd-Tcells", "DN-Tcells", "DP-Tcells"))
saveRDS(fcs10k.seurat, "fcs10k.seurat_Tcells.rds")
