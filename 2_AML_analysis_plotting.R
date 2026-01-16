# Install Required Libraries ----
if (!require("remotes", quietly = TRUE)) {
  install.packages("remotes")
}
remotes::install_github("phipsonlab/speckle", build_vignettes = TRUE, dependencies = "Suggest")

if (!require("BiocManager", quietly = TRUE)) {
  install.packages("BiocManager")
}
BiocManager::install(version = "3.19")

# Install Bioconductor and CRAN dependencies
required_packages <- c(
  "Seurat",
  "ggplot2",
  "patchwork",
  "speckle"
)
BiocManager::install(required_packages, update = TRUE)

# Load Required Libraries ----
library(Seurat)
library(dplyr)
library(reshape)
library(ggplot2)
library(patchwork)
library(gt)
library(gtsummary)
library(speckle)
library(tidyr)
library(tibble)
library(circlize)
library(ComplexHeatmap)
library(survival)
library(survminer)

# Set Working Directory ----
dir.create(file.path(dirname(rstudioapi::getActiveDocumentContext()$path), "results"))
setwd(file.path(dirname(rstudioapi::getActiveDocumentContext()$path), "results"))

# Metadata summary table ----
fcs10k.seurat <- readRDS("fcs10k.seurat.rds")
filtered_metadata <- fcs10k.seurat@meta.data %>%
  filter(!duplicated(sample_id), disease_id != "HD") %>%
  mutate(disease_state = factor(disease_state, levels = c("NewDx", "RelRef", "Remission")))

# Create summary table
summary_table <- filtered_metadata %>%
  tbl_summary(
    include = c("TP.Age", "PT.Gender", "secondary.AML", "BM.Blast.Pct", "PB.Blast.Pct", "PB.WBC"),
    by = disease_state,
    label = list(
      TP.Age ~ "Age (years)",
      PT.Gender ~ "Gender",
      secondary.AML ~ "sAML",
      BM.Blast.Pct ~ "BM Blast %",
      PB.Blast.Pct ~ "PB Blast %",
      PB.WBC ~ "WBC 10^3/mm3"
    ),
    type = list(where(is.numeric) ~ "continuous"),
    statistic = list(all_continuous() ~ "{median} ({p0}, {p100})")
  ) %>%
  modify_footnote(all_stat_cols() ~ "Median (Range) or Number (%)") %>%
  bold_labels() %>%
  modify_caption(paste0("**Samples Characteristics** \n
                        ",
                        nrow(unique(filtered_metadata %>% filter(disease_id != "HD") %>% distinct(sample_id)))
                        ,
                        " samples from ",
                        nrow(unique(filtered_metadata %>% filter(disease_id != "HD") %>% distinct(patient_id)))
                        ,
                        " patients")) %>%
  as_gt() %>%
  gtsave("Table1.Samples_characteristics_table.html")


# Fig1B-D. UMAP plots ----
fcs10k.seurat <- readRDS("fcs10k.seurat.rds")
fcs10k.seurat_myeloid <- readRDS("./fcs10k.seurat_myeloid.rds")
fcs10k.seurat_lymphoid <- readRDS("./fcs10k.seurat_lymphoid.rds")

pdf("./Fig1B-D.UMAP_annotated.pdf", width = 4.5, height = 3)
axis <- ggh4x::guide_axis_truncated(
  trunc_lower = unit(0, "npc"),
  trunc_upper = unit(15, "mm")
)

### Fig1B. Myeloid & Lymphoid ----
fcs10k.seurat$annotation <- factor(fcs10k.seurat$annotation, levels = c(
  "Lymphoid.CD4+T-cells", "Lymphoid.CD8+T-cells", 
  "Lymphoid.B-cells", "Lymphoid.NK-cells",
  "Myeloid.CD64+CD14+", "Myeloid.CD45.low", "Myeloid.CD34+"
))
clusters <- factor(levels(fcs10k.seurat$annotation), levels = c(
  "Lymphoid.CD4+T-cells", "Lymphoid.CD8+T-cells", 
  "Lymphoid.B-cells", "Lymphoid.NK-cells",
  "Myeloid.CD64+CD14+", "Myeloid.CD45.low", "Myeloid.CD34+"
))
colors_assigned <- c("#1E90FF", "#008000", "#FFD700", "#FB9A99", "#FDBF6F", "#CAB2D6", "#98FB98")

names(colors_assigned) <- clusters
umap_all <- DimPlot(fcs10k.seurat, reduction = "umap_harmony",
                    group.by = "annotation", repel = TRUE, label = FALSE, 
                    raster = TRUE) + 
  ggtitle("Myeloid & Lymphoid cells") +  
  theme(legend.position = "right") +  
  coord_fixed() +  
  guides(x = axis, y = axis) +  
  theme(
    axis.line = element_line(arrow = arrow(length = unit(3, "mm"), 
                                           angle = 20,
                                           type = "closed"), 
                             linewidth = 0.5),  
    axis.title = element_text(size = 10, hjust = 0),  
    axis.text = element_text(size = 10),  
    legend.text = element_text(size = 10),  
    legend.title = element_text(size = 10),  
    plot.title = element_text(size = 10, hjust = 0.5)  
  ) + 
  scale_x_continuous(name = "UMAP1", breaks = NULL) +  
  scale_y_continuous(name = "UMAP2", breaks = NULL) +  
  scale_color_manual(values = colors_assigned)
plot(umap_all)

### Fig1C. Myeloid ----
fcs10k.seurat_myeloid$annotation <- factor(fcs10k.seurat_myeloid$annotation, levels = c(
  "CD64+", "CD45_low", "CD71+", "CD34+", 
  "CD34+CD90+", "CD123+", "CD38+"
))
clusters <- factor(levels(fcs10k.seurat$annotation_final), levels = c(
  "CD4+Tm", "CD4+Tn", "CD8+Tn", "CD8+Tm", "T-cell.GPR56+", 
  "NK-cells.CD56dim", "NK-cells.CD56bright", "B-cells", 
  "CD64+", "CD45_low", "CD71+", "CD34+", 
  "CD34+CD90+", "CD123+", "CD38+"
))
colors_assigned <- c("#1E90FF", "#B22222", "#008000", "#6A3D9A", "#FF7F00", "#FFD700", "#87CEEB", "#FB9A99", "#98FB98", "#00CED1", "#CAB2D6", "#FDBF6F", "#BEBEBE", "#F0E68C", "#800000")
names(colors_assigned) <- clusters
umap_myeloid <- DimPlot(fcs10k.seurat_myeloid, reduction = "umap_harmony",
                    group.by = "annotation", repel = TRUE, label = FALSE, 
                    raster = TRUE) + 
  ggtitle("Myeloid cells") +  
  theme(legend.position = "right") +  
  coord_fixed() +  
  guides(x = axis, y = axis) +  
  theme(
    axis.line = element_line(arrow = arrow(length = unit(3, "mm"), 
                                           angle = 20,
                                           type = "closed"), 
                             linewidth = 0.5),  
    axis.title = element_text(size = 10, hjust = 0),  
    axis.text = element_text(size = 10),  
    legend.text = element_text(size = 10),  
    legend.title = element_text(size = 10),  
    plot.title = element_text(size = 10, hjust = 0.5)  
  ) + 
  scale_x_continuous(name = "UMAP1", breaks = NULL) +  
  scale_y_continuous(name = "UMAP2", breaks = NULL) +  
  scale_color_manual(values = colors_assigned)
plot(umap_myeloid)

### Fig1D. Lymphoid ----
fcs10k.seurat_lymphoid$annotation <- factor(fcs10k.seurat_lymphoid$annotation, levels = c(
  "CD4+Tm", "CD4+Tn", "CD8+Tn", "CD8+Tm", "T-cell.GPR56+", 
  "NK-cells.CD56dim", "NK-cells.CD56bright", "B-cells"
))
umap_lymphoid <- DimPlot(fcs10k.seurat_lymphoid, reduction = "umap_harmony",
                        group.by = "annotation", repel = TRUE, label = FALSE, 
                        raster = TRUE) + 
  ggtitle("Lymphoid cells") +  
  theme(legend.position = "right") +  
  coord_fixed() +  
  guides(x = axis, y = axis) +  
  theme(
    axis.line = element_line(arrow = arrow(length = unit(3, "mm"), 
                                           angle = 20,
                                           type = "closed"), 
                             linewidth = 0.5),  
    axis.title = element_text(size = 10, hjust = 0),  
    axis.text = element_text(size = 10),  
    legend.text = element_text(size = 10),  
    legend.title = element_text(size = 10),  
    plot.title = element_text(size = 10, hjust = 0.5)  
  ) + 
  scale_x_continuous(name = "UMAP1", breaks = NULL) +  
  scale_y_continuous(name = "UMAP2", breaks = NULL) +  
  scale_color_manual(values = colors_assigned)
plot(umap_lymphoid)

dev.off()


# Fig1E. Heatmap Expression ----
fcs10k.seurat$annotation_final <- factor(fcs10k.seurat$annotation_final, levels = c(
  "CD4+Tm", "CD4+Tn", "CD8+Tn", "CD8+Tm", "T-cell.GPR56+", 
  "NK-cells.CD56dim", "NK-cells.CD56bright", "B-cells", 
  "CD64+", "CD45_low", "CD71+", "CD34+", 
  "CD34+CD90+", "CD123+", "CD38+"
))
heatmap_markers <- c("NKG2A", "HLADRDPDQ", "CD45", "CD71", "CD3", "CD38", "CD94", "CD8", "CD33", "CD45RO", "CD16", "CD4", "CD56", "HLAABC", "GPR56", "CD90", "CD14", "CD34", "CD123", "CD64", "CD45RA", "CD11c", "CD19", "CD11b")

clusters <- factor(levels(fcs10k.seurat$annotation_final), levels = c(
  "CD4+Tm", "CD4+Tn", "CD8+Tn", "CD8+Tm", "T-cell.GPR56+", 
  "NK-cells.CD56dim", "NK-cells.CD56bright", "B-cells", 
  "CD64+", "CD45_low", "CD71+", "CD34+", 
  "CD34+CD90+", "CD123+", "CD38+"
))

mat <- AverageExpression(fcs10k.seurat, assays = "originalexp",
                         features = heatmap_markers, return.seurat = FALSE,
                         group.by = c("annotation_final"),
                         layer = "data",
                         verbose = TRUE
)
scaled_mat = t(scale(t(mat$originalexp)))
clusters <- factor(colnames(scaled_mat), levels = colnames(scaled_mat))
colors_assigned <- c("#1E90FF", "#B22222", "#008000", "#6A3D9A", "#FF7F00", "#87CEEB", "#FB9A99", "#FFD700", "#FDBF6F", "#CAB2D6", "#BEBEBE", "#98FB98", "#00CED1", "#F0E68C", "#800000")
names(colors_assigned) <- clusters

pdf("./Fig1E.Heatmap_surface_markers_annotated_averaged.pdf", width = 8, height = 8) 
heatmap_expression <- ComplexHeatmap::Heatmap(scaled_mat,
                                              height = unit(3.5, "mm")*nrow(scaled_mat),
                                              width = unit(5, "mm")*ncol(scaled_mat),
                                              column_title = NULL,
                                              cluster_rows = TRUE,
                                              show_row_dend = FALSE,
                                              cluster_columns = FALSE,
                                              show_column_names = FALSE,
                                              show_row_names = TRUE,
                                              row_names_gp = grid::gpar(fontsize = 8),  # Row names font size
                                              column_split = clusters,
                                              column_gap = unit(0.5, "mm"),
                                              border = FALSE,
                                              top_annotation = ComplexHeatmap::HeatmapAnnotation(
                                                Cluster = clusters,
                                                annotation_name_gp = gpar(fontsize = 10, fontface = "bold"),
                                                col = list(Cluster = colors_assigned),
                                                annotation_legend_param = list(
                                                  title_gp = grid::gpar(fontsize = 10, fontface = "bold"),
                                                  labels_gp = grid::gpar(fontsize = 8),
                                                  grid_width = unit(4, "mm"),
                                                  grid_height = unit(4, "mm")
                                                )
                                              ), heatmap_legend_param = list(
                                                title = "Scaled Expression",
                                                title_gp = grid::gpar(fontsize = 8, fontface = "bold"),
                                                labels_gp = grid::gpar(fontsize = 8),
                                                legend_label_gp = grid::gpar(fontsize = 8),
                                                direction = "horizontal"
                                              )
)
draw(heatmap_expression, heatmap_legend_side = "right", merge_legend = TRUE)
dev.off()


# Fig1F.Disease-state enrichment Analysis ----
fcs10k.seurat <- readRDS("fcs10k.seurat.rds")
fcs10k.seurat_myeloid <- readRDS("./fcs10k.seurat_myeloid.rds")
fcs10k.seurat_lymphoid <- readRDS("./fcs10k.seurat_lymphoid.rds")

### Ro/e disease state
counts <- table(fcs10k.seurat$annotation_final, fcs10k.seurat$disease_state)

cluster_order <- c("CD4+Tm", "CD4+Tn", "CD8+Tn", "CD8+Tm", "T-cell.GPR56+", "NK-cells.CD56dim", "NK-cells.CD56bright", "B-cells", "CD64+", "CD45_low", "CD71+", "CD34+", "CD34+CD90+", "CD123+", "CD38+")
state_order <- c("Healthy", "NewDx", "RelRef", "Remission")

ro_e_calc <- function(contingency_table) {
  # Perform chi-squared test
  chi_squared_test <- chisq.test(contingency_table)
  
  # Calculate Ro/e = observed / expected
  ro_e <- chi_squared_test$observed / chi_squared_test$expected
  
  # Return the Ro/e values as a data frame
  ro_e <- as.matrix(ro_e)
  rownames(ro_e) <- rownames(contingency_table)
  colnames(ro_e) <- colnames(contingency_table)
  
  return(ro_e)
}
ro_e <- ro_e_calc(counts)
ro_e[ro_e>3]<- 3
ro_e <- ro_e[cluster_order,state_order]

fcs10k.seurat_AML <- subset(fcs10k.seurat, subset = disease_state %in% c("NewDx", "RelRef", "Remission"))
pvalue_df <- data.frame(matrix(NA, nrow = length(cluster_order), ncol = length(state_order),
                               dimnames = list(cluster_order, state_order)))
for (state in c("NewDx", "RelRef", "Remission")) {
  propeller_output <- propeller(clusters = fcs10k.seurat_AML$annotation_final,
                                sample = fcs10k.seurat_AML$sample_id,
                                group = ifelse(fcs10k.seurat_AML$disease_state == state,
                                               state,
                                               "others")) %>%
    as.data.frame()
  propeller_output <- propeller_output[cluster_order,]
  pvalue_df[[state]] <- propeller_output$P.Value
}
pvalue_df <- pvalue_df[,c("Healthy", "NewDx", "RelRef", "Remission")]
# Create text annotations and conditional formatting in one step
annotation_df <- apply(pvalue_df, c(1, 2), function(x) {
  if (is.na(x)) {
    ''
  } else if (x < 0.0001) {
    '***'
  } else if (x < 0.001) {
    '**'
  } else if (x < 0.05) {
    '*'
  } else {
    ''
  }
})

heatmap_ro_e <- Heatmap(
  ro_e,
  na_col = "grey90",
  height = unit(5, "mm")*nrow(ro_e),
  width = unit(5, "mm")*ncol(ro_e),
  name = paste("Ro/e", sep = ""),
  border_gp = grid::gpar(col = "black", lty = 1),
  rect_gp = grid::gpar(col = "white", lwd = 1),
  col = c(colorRampPalette(c('#313695','white'))(29),
          #colorRampPalette(c('#e0f3f8','#ffffbf'))(2),
          colorRampPalette(c('white','#ff7f00'))(60)),
  cluster_rows = FALSE,
  cluster_columns = FALSE,
  show_row_names = TRUE,
  show_column_names = TRUE,
  column_title = NULL,
  column_split = NULL,
  row_split = NULL,
  row_names_gp = gpar(fontsize = 10),
  heatmap_legend_param = list(
    legend_direction = "horizontal"),
  cell_fun = function(j, i, x, y, width, height, fill) {
    grid.text(annotation_df[i, j], x, y, gp = gpar(fontsize = 8))
  }
)

pdf("./Fig1F.Heatmap_Roe_disease_state.pdf", width = 4, height = 6) 
draw(heatmap_ro_e, heatmap_legend_side = "bottom")
dev.off()


### S.Fig1B. Proportion disease state ----
fcs10k.seurat <- readRDS("fcs10k.seurat.rds")
props <- getTransformedProps(fcs10k.seurat$annotation_final, fcs10k.seurat$sample_id, transform = "logit")
Proportions <- as.vector(t(props$Proportions))
Samples <- rep(colnames(props$Proportions), nrow(props$Proportions))
Samples <- factor(Samples, levels = unique(fcs10k.seurat$sample_id))
Cluster <- rep(rownames(props$Proportions), each = ncol(props$Proportions))
Cluster <- factor(Cluster, levels = c("CD4+Tm", "CD4+Tn", "CD8+Tn", "CD8+Tm", "T-cell.GPR56+", "NK-cells.CD56dim", "NK-cells.CD56bright", "B-cells", "CD64+", "CD45_low", "CD71+", "CD34+", "CD34+CD90+", "CD123+", "CD38+"))

# Match rows based on sample ID
matched_rows <- fcs10k.seurat@meta.data[fcs10k.seurat$sample_id %in% Samples, ]

group_col <- "disease_state"
# Create the grouping vector based on group_col
grouping_vector <- sapply(Samples, function(x) {
  matched_values <- matched_rows[, group_col][matched_rows$sample_id == x]
  if (length(matched_values) > 0) matched_values[1] else NA
})

disease_state_vector <- sapply(Samples, function(x) {
  matched_values <- matched_rows[, "disease_state"][matched_rows$sample_id == x]
  if (length(matched_values) > 0) matched_values[1] else NA
})

# Prepare the data frame for plotting
dataframe <- data.frame(SampleID = Samples, Proportions = Proportions,
                        Cluster = Cluster, Disease_State = disease_state_vector,
                        group_col = grouping_vector)
colnames(dataframe)[colnames(dataframe) == "group_col"] <- group_col

wide_data <- dataframe %>%
  select(-c(Disease_State, disease_state)) %>%
  pivot_wider(names_from = "Cluster", values_from = "Proportions") %>%
  column_to_rownames(var = "SampleID") %>%
  mutate(across(everything(), as.numeric)) %>%
  as.matrix()

# Compute distance matrix and perform clustering
dist_matrix <- as.dist(1 - cor(t(wide_data), method = "pearson"))
dist_matrix <- dist(wide_data)
clustering <- hclust(dist_matrix, method = "complete")

# Reorder SampleID based on clustering
clustered_order <- rownames(wide_data)[clustering$order]
dataframe <- dataframe %>%
  mutate(SampleID = factor(SampleID, levels = clustered_order))
dataframe$Disease_State <- gsub("Healthy", "H", dataframe$Disease_State)
dataframe$Disease_State <- factor(dataframe$Disease_State, levels = c("H", "NewDx", "RelRef", "Remission") )
proportion_plot <- ggplot(dataframe, aes(x = SampleID, y = Proportions, fill = Cluster)) +
  geom_bar(stat = "identity") +
  facet_grid(~ Disease_State, space = "free", scales = "free_x") +
  ylab("Proportions in PBMC") +
  xlab(NULL) + 
  scale_fill_manual(values = c("#1E90FF", "#B22222", "#008000", "#6A3D9A", "#FF7F00", "#87CEEB", "#FB9A99", "#FFD700", "#FDBF6F", "#CAB2D6", "#BEBEBE", "#98FB98", "#00CED1", "#F0E68C", "#800000")) +
  theme_minimal() +
  theme(
    axis.text.y = element_text(size = 6),
    axis.title.y = element_text(size = 8),
    axis.ticks.y = element_line(),
    strip.text.x = element_text(size = 8, face = "bold", margin = margin(t = 0, r = 0, b = 0, l = 0)),
    strip.text.y = element_text(size = 8, face = "bold", margin = margin(t = 0, r = 0, b = 0, l = 0)),
    strip.placement = "inside",
    strip.clip = "off",
    strip.background = element_blank(),
    axis.title.x = element_blank(),
    axis.text.x = element_blank(),
    axis.ticks.x = element_blank(),
    legend.key.size = unit(3, "mm"),
    legend.title = element_text(size = 8, face = "bold"),
    legend.text = element_text(size = 6),
    legend.position = "bottom",
    legend.direction = "horizontal",
    legend.margin = margin(t = -15, l = -5),
    panel.grid = element_blank()
  ) +
  guides(fill = guide_legend(ncol = 6))

pdf("./S.Fig1B.Proportions_disease_state.pdf", width = 5, height = 3) 
print(proportion_plot)
dev.off()


# Samples clustering Analysis ----
fcs10k.seurat <- readRDS("fcs10k.seurat.rds")
fcs10k.seurat <- subset(fcs10k.seurat, subset = disease_id != "HD")
fcs10k.seurat$sample_id <- factor(fcs10k.seurat$sample_id)
fcs10k.seurat_myeloid <- readRDS("./fcs10k.seurat_myeloid.rds")
fcs10k.seurat_myeloid <- subset(fcs10k.seurat_myeloid, subset = disease_id != "HD")
fcs10k.seurat_myeloid$sample_id <- factor(fcs10k.seurat_myeloid$sample_id)
fcs10k.seurat_lymphoid <- readRDS("./fcs10k.seurat_lymphoid.rds")
fcs10k.seurat_lymphoid <- subset(fcs10k.seurat_lymphoid, subset = disease_id != "HD")
fcs10k.seurat_lymphoid$sample_id <- factor(fcs10k.seurat$sample_id)

### Fig1G. Samples Clustering Myeloid ----
props_Myeloid <- getTransformedProps(fcs10k.seurat_myeloid$annotation, fcs10k.seurat_myeloid$sample_id, transform = "logit")
Proportions_Myeloid <- as.matrix(props_Myeloid$Proportions)
Proportions_Myeloid <- Proportions_Myeloid[, colSums(is.na(Proportions_Myeloid)) < nrow(Proportions_Myeloid)]
distance_matrix <- as.dist(1 - cor(Proportions_Myeloid, method = "pearson"))
hclust_result <- hclust(distance_matrix, method = "complete")
n_clusters <- 6
clusters <- cutree(hclust_result, k = n_clusters)
clusters <- setNames(paste0("CM", clusters), names(clusters))
clusters <- factor(clusters)

unique_colors <- c("#00CED1", "#FDBF6F", "#CAB2D6", "#BEBEBE", "#98FB98", "#F0E68C")
colors_assigned <- unique_colors[clusters]
names(colors_assigned) <- clusters

heatmap_Myeloid <- Heatmap(
  Proportions_Myeloid,
  na_col = "grey90",
  height = unit(5, "mm")*nrow(Proportions_Myeloid),
  width = unit(1, "mm")*ncol(Proportions_Myeloid),
  name = paste("Proportion in Myeloid", sep = ""),
  border_gp = grid::gpar(col = "black", lty = 0),
  rect_gp = grid::gpar(col = "white", lwd = 0),
  col = c(colorRampPalette(c('#313695','white'))(29),
          #colorRampPalette(c('#e0f3f8','#ffffbf'))(2),
          colorRampPalette(c('white','#ff7f00'))(60)),
  cluster_rows = TRUE,
  #cluster_columns = as.dendrogram(hclust_result),
  show_row_names = TRUE,
  show_column_names = FALSE,
  column_title = NULL,
  column_split = clusters, #grouping_vector,
  column_dend_reorder = TRUE,
  row_dend_reorder = FALSE,
  show_row_dend = FALSE,
  row_split = NULL,
  row_names_gp = gpar(fontsize = 10),
  heatmap_legend_param = list(
    legend_direction = "horizontal",
    legend_width = unit(4, "cm"),
    at = c(0, 0.5, 1)),
  top_annotation = ComplexHeatmap::HeatmapAnnotation(Cluster = clusters,
                                                     col = list(Cluster = colors_assigned),
                                                     annotation_legend_param = list(Cluster = list(nrow=2)
                                                     ))
)

pdf("./Fig1G.Heatmap_Myeloid_samples_cluster.pdf", width = 12, height = 6) 
draw(heatmap_Myeloid, heatmap_legend_side = "bottom", annotation_legend_side = "bottom", merge_legend = TRUE)
dev.off()


#### Fig1H. Patient Sample Distribution by Myeloid Cluster and Disease State ----
sample_cluster_Myeloid_df <- data.frame(sample_id = names(clusters), sample_cluster = clusters)
metadata <- fcs10k.seurat@meta.data %>%
  filter(!duplicated(sample_id)) %>%
  type.convert(as.is=FALSE)
metadata <- left_join(metadata, sample_cluster_Myeloid_df, by = "sample_id")
metadata <- metadata %>% filter(!is.na(sample_cluster))
cluster_disease_state <- table(metadata$disease_state, metadata$sample_cluster) %>%
  as.data.frame()
colnames(cluster_disease_state) <- c("DiseaseState", "Cluster", "Count")

unique_colors <- c("#00CED1", "#FDBF6F", "#CAB2D6", "#BEBEBE", "#98FB98", "#F0E68C")
names(unique_colors) <- unique(metadata$sample_cluster)

p0 <- ggplot(cluster_disease_state, aes(x = DiseaseState, y = Count, fill = Cluster)) + 
  geom_bar(stat = "identity", color = "black", size = 0) +
  labs(title = "Patient Samples count by Cluster and Disease State",
       x = "Disease State", y = "Samples Count") +
  scale_fill_manual(values = unique_colors) +
  theme_classic() +
  scale_y_continuous(expand = c(0, 0)) +
  theme(axis.text.x = element_text(size = 10, angle = 90, hjust = 1, vjust = 0.5),
        axis.title.x = element_blank(),
        axis.ticks.x = element_blank(),
        axis.text.y = element_text(size = 10),
        axis.title.y = element_text(size = 10, face = "bold"),
        legend.key.size = unit(5, "mm"),
        legend.title = element_text(size = 10, face = "bold"),
        legend.text = element_text(size = 10),
        panel.grid = element_blank()
  )
pdf("./Fig1H.Patient_Samples_count_Myeloid_Cluster_Disease_State.pdf", width = 2, height = 3) 
print(p0)
dev.off()

#### S.Fig1C. Kaplan-Meier curves for OS ----
sample_cluster_Myeloid_df <- data.frame(sample_id = names(clusters), sample_cluster = clusters)
metadata <- fcs10k.seurat@meta.data %>%
  filter(disease_state %in% c("NewDx")) %>%
  filter(!duplicated(sample_id)) %>%
  type.convert(as.is=FALSE)
metadata <- left_join(metadata, sample_cluster_Myeloid_df, by = "sample_id")
metadata <- metadata %>% filter(!is.na(sample_cluster))
metadata$Deceased <- as.numeric(ifelse(metadata$Deceased == "Y", 1, 0))
metadata$OS.time <- as.numeric(metadata$OS.time)
metadata <- metadata %>% mutate(OS = Surv(OS.time, Deceased))

km_fit_os <- surv_fit(OS ~ sample_cluster, data = metadata)
km_plot_os <- ggsurvplot(km_fit_os, data = metadata,
                         pval = TRUE, conf.int = FALSE, risk.table = TRUE,
                         risk.table.height = 0.35,
                         legend.title = sub("=.*$", "", dplyr::first(names(km_fit_os$strata))),
                         legend.labs = sub("^[^=]*=", "", names(km_fit_os$strata)),
                         legend = "none",
                         palette = c("#00CED1", "#FDBF6F", "#CAB2D6", "#BEBEBE", "#98FB98", "#F0E68C"), 
                         xlab = "Time (Days)", ylab = "Overall Survival (OS)",
                         fontsize =3.5,
                         ggtheme = theme_bw(base_size = 10),
                         tables.theme = theme(axis.text.x = element_blank(),
                                              axis.title.x = element_blank(),
                                              axis.ticks.x = element_blank())
)
km_plot_os$table$theme$axis.text.y$size = 10
km_plot_os$table$theme$axis.text.y$face = "bold"
km_plot_os$table$labels$y <- "Cluster"

pdf("./S.Fig1C.Samples_Myeloid_Cluster_survival.pdf", width = 3, height = 4) 
print(km_plot_os, newpage = FALSE)
dev.off()


### Fig1I. Samples Clustering Lymphoid ----
props_Lymphoid <- getTransformedProps(fcs10k.seurat_lymphoid$annotation, fcs10k.seurat_lymphoid$sample_id, transform = "logit")
Proportions_Lymphoid <- as.matrix(props_Lymphoid$Proportions)
Proportions_Lymphoid <- Proportions_Lymphoid[, colSums(is.na(Proportions_Lymphoid)) < nrow(Proportions_Lymphoid)]
distance_matrix <- as.dist(1 - cor(Proportions_Lymphoid, method = "pearson"))
hclust_result <- hclust(distance_matrix, method = "complete")
n_clusters <- 6
clusters <- cutree(hclust_result, k = n_clusters)
clusters <- setNames(paste0("CL", clusters), names(clusters))
clusters <- factor(clusters)

unique_colors <- c("#1E90FF", "#FFD700", "#008000", "#FB9A99", "#B22222", "#87CEEB")
colors_assigned <- unique_colors[clusters]
names(colors_assigned) <- clusters

heatmap_Lymphoid <- Heatmap(
  Proportions_Lymphoid,
  na_col = "grey90",
  height = unit(5, "mm")*nrow(Proportions_Lymphoid),
  width = unit(1, "mm")*ncol(Proportions_Lymphoid),
  name = paste("Proportion in Lymphoid", sep = ""),
  border_gp = grid::gpar(col = "black", lty = 0),
  rect_gp = grid::gpar(col = "white", lwd = 0),
  col = c(colorRampPalette(c('#313695','white'))(29),
          #colorRampPalette(c('#e0f3f8','#ffffbf'))(2),
          colorRampPalette(c('white','#ff7f00'))(60)),
  cluster_rows = TRUE,
  #cluster_columns = as.dendrogram(hclust_result),
  show_row_names = TRUE,
  show_column_names = FALSE,
  column_title = NULL,
  column_split = clusters, #grouping_vector,
  column_dend_reorder = TRUE,
  row_dend_reorder = FALSE,
  show_row_dend = FALSE,
  row_split = NULL,
  row_names_gp = gpar(fontsize = 10),
  heatmap_legend_param = list(
    legend_direction = "horizontal",
    legend_width = unit(4, "cm"),
    at = c(0, 0.5, 1)),
  top_annotation = ComplexHeatmap::HeatmapAnnotation(Cluster = clusters,
                                                     col = list(Cluster = colors_assigned),
                                                     annotation_legend_param = list(Cluster = list(nrow=2)
                                                     ))
)

pdf("./Fig1I.Heatmap_lymphoid_samples_cluster.pdf", width = 12, height = 6) 
draw(heatmap_Lymphoid, heatmap_legend_side = "bottom", annotation_legend_side = "bottom", merge_legend = TRUE)
dev.off()


#### Fig1J. Patient Sample Distribution by Lymphoid Cluster and Disease State ----
sample_cluster_Lymphoid_df <- data.frame(sample_id = names(clusters), sample_cluster = clusters)
metadata <- fcs10k.seurat@meta.data %>%
  filter(!duplicated(sample_id)) %>%
  type.convert(as.is=FALSE)
metadata <- left_join(metadata, sample_cluster_Lymphoid_df, by = "sample_id")
metadata <- metadata %>% filter(!is.na(sample_cluster))
cluster_disease_state <- table(metadata$disease_state, metadata$sample_cluster) %>%
  as.data.frame()
colnames(cluster_disease_state) <- c("DiseaseState", "Cluster", "Count")

unique_colors <- c("#1E90FF", "#FFD700", "#008000", "#FB9A99", "#B22222", "#87CEEB")
names(unique_colors) <- unique(metadata$sample_cluster)

p0 <- ggplot(cluster_disease_state, aes(x = DiseaseState, y = Count, fill = Cluster)) + 
  geom_bar(stat = "identity", color = "black", size = 0) +
  labs(title = "Patient Samples count by Cluster and Disease State",
       x = "Disease State", y = "Samples Count") +
  scale_fill_manual(values = unique_colors) +
  theme_classic() +
  scale_y_continuous(expand = c(0, 0)) +
  theme(axis.text.x = element_text(size = 10, angle = 90, hjust = 1, vjust = 0.5),
        axis.title.x = element_blank(),
        axis.ticks.x = element_blank(),
        axis.text.y = element_text(size = 10),
        axis.title.y = element_text(size = 10, face = "bold"),
        legend.key.size = unit(5, "mm"),
        legend.title = element_text(size = 10, face = "bold"),
        legend.text = element_text(size = 10),
        panel.grid = element_blank()
  )
pdf("./Fig1J.Patient_Samples_count_Lymphoid_Cluster_Disease_State.pdf", width = 2, height = 3) 
print(p0)
dev.off()

#### S.Fig1D. Kaplan-Meier curves for OS ----
sample_cluster_Lymphoid_df <- data.frame(sample_id = names(clusters), sample_cluster = clusters)
metadata <- fcs10k.seurat@meta.data %>%
  filter(disease_state %in% c("NewDx")) %>%
  filter(!duplicated(sample_id)) %>%
  type.convert(as.is=FALSE)
metadata <- left_join(metadata, sample_cluster_Lymphoid_df, by = "sample_id")
metadata <- metadata %>% filter(!is.na(sample_cluster))
metadata$Deceased <- as.numeric(ifelse(metadata$Deceased == "Y", 1, 0))
metadata$OS.time <- as.numeric(metadata$OS.time)
metadata <- metadata %>% mutate(OS = Surv(OS.time, Deceased))

km_fit_os <- surv_fit(OS ~ sample_cluster, data = metadata)
km_plot_os <- ggsurvplot(km_fit_os, data = metadata,
                         pval = TRUE, conf.int = FALSE, risk.table = TRUE,
                         risk.table.height = 0.35,
                         legend.title = sub("=.*$", "", dplyr::first(names(km_fit_os$strata))),
                         legend.labs = sub("^[^=]*=", "", names(km_fit_os$strata)),
                         legend = "none",
                         palette = c("#1E90FF", "#FFD700", "#FB9A99", "#B22222", "#87CEEB"), 
                         xlab = "Time (Days)", ylab = "Overall Survival (OS)",
                         fontsize =3.5,
                         ggtheme = theme_bw(base_size = 10),
                         tables.theme = theme(axis.text.x = element_blank(),
                                              axis.title.x = element_blank(),
                                              axis.ticks.x = element_blank())
)
km_plot_os$table$theme$axis.text.y$size = 10
km_plot_os$table$theme$axis.text.y$face = "bold"
km_plot_os$table$labels$y <- "Cluster"

pdf("./S.Fig1D.Samples_Lymphoid_Cluster_survival.pdf", width = 3, height = 4) 
print(km_plot_os, newpage = FALSE)
dev.off()

### Fig1K. Myeloid/Lymphoid Clustering overlap ----
sample_cluster_Myeloid_df
sample_cluster_Lymphoid_df
Myeloid_Lymphoid_clusters <- inner_join(sample_cluster_Myeloid_df, sample_cluster_Lymphoid_df,
                                        by = "sample_id", suffix = c("_Myeloid", "_Lymphoid"))
colnames(Myeloid_Lymphoid_clusters) <- c("sample_id", "sample_cluster_Myeloid", "sample_cluster_Lymphoid")
contingency_table <- table(Myeloid_Lymphoid_clusters$sample_cluster_Myeloid,
                           Myeloid_Lymphoid_clusters$sample_cluster_Lymphoid)
chi_test <- chisq.test(contingency_table)
ro_e <- chi_test$observed / chi_test$expected
ro_e[ro_e>3]<- 3
ro_e <- t(ro_e)

myeloid_clusters <- unique(Myeloid_Lymphoid_clusters$sample_cluster_Myeloid)
lymphoid_clusters <- unique(Myeloid_Lymphoid_clusters$sample_cluster_Lymphoid)

# Calculate p-values and adjust them
p_values <- expand.grid(myeloid = myeloid_clusters, lymphoid = lymphoid_clusters) %>%
  rowwise() %>%
  mutate(p_value = fisher.test(matrix(c(
    sum(Myeloid_Lymphoid_clusters$sample_cluster_Myeloid == myeloid & Myeloid_Lymphoid_clusters$sample_cluster_Lymphoid == lymphoid),
    sum(Myeloid_Lymphoid_clusters$sample_cluster_Myeloid == myeloid & Myeloid_Lymphoid_clusters$sample_cluster_Lymphoid != lymphoid),
    sum(Myeloid_Lymphoid_clusters$sample_cluster_Myeloid != myeloid & Myeloid_Lymphoid_clusters$sample_cluster_Lymphoid == lymphoid),
    sum(Myeloid_Lymphoid_clusters$sample_cluster_Myeloid != myeloid & Myeloid_Lymphoid_clusters$sample_cluster_Lymphoid != lymphoid)
  ), nrow = 2))$p.value) %>%
  ungroup() %>%
  mutate(p_value_adj = p.adjust(p_value, method = "bonferroni"))

# Create p-value matrix
p_value_matrix <- matrix(NA, nrow = length(myeloid_clusters), ncol = length(lymphoid_clusters),
                         dimnames = list(myeloid_clusters, lymphoid_clusters))

# Fill the matrix with p-values
p_value_matrix[cbind(p_values$myeloid, p_values$lymphoid)] <- p_values$p_value
p_value_matrix <- t(p_value_matrix)

# Create text annotations and conditional formatting in one step
annotation_df <- apply(p_value_matrix, c(1, 2), function(x) {
  if (is.na(x)) {
    'n.a.'
  } else if (x < 0.0001) {
    '***'
  } else if (x < 0.001) {
    '**'
  } else if (x < 0.05) {
    '*'
  } else {
    ''
  }
})

heatmap_ro_e <- Heatmap(
  ro_e,
  na_col = "grey90",
  height = unit(5, "mm")*nrow(ro_e),
  width = unit(5, "mm")*ncol(ro_e),
  name = paste("Ro/e", sep = ""),
  border_gp = grid::gpar(col = "black", lty = 1),
  rect_gp = grid::gpar(col = "white", lwd = 1),
  col = c(colorRampPalette(c('#313695','white'))(29),
          #colorRampPalette(c('#e0f3f8','#ffffbf'))(2),
          colorRampPalette(c('white','#ff7f00'))(60)),
  cluster_rows = FALSE,
  cluster_columns = FALSE,
  show_row_names = TRUE,
  show_column_names = TRUE,
  column_title = NULL,
  column_split = NULL,
  row_names_gp = gpar(fontsize = 10),
  column_names_gp = gpar(fontsize = 10),
  heatmap_legend_param = list(
    legend_direction = "horizontal",
    legend_width = unit(3, "cm")),
  cell_fun = function(j, i, x, y, width, height, fill) {
    grid.text(annotation_df[i, j], x, y, gp = gpar(fontsize = 8))
  }
)
pdf("./Fig1K.Heatmap_Roe_Myeloid_Lymphoid_Clustering_overlap.pdf", width = 4, height = 6) 
draw(heatmap_ro_e, heatmap_legend_side = "bottom")
dev.off()


# Fig3A. Mutation heatmap ----
fcs10k.seurat <- readRDS("fcs10k.seurat.rds")
filtered_metadata_mutations <- fcs10k.seurat@meta.data %>%
  filter(!duplicated(sample_id), disease_id != "HD") %>%
  mutate(disease_state = factor(disease_state, levels = c("NewDx", "RelRef", "Remission"))) %>%
  arrange(disease_state) %>%
  select(sample_id, disease_state,
         NGS.ASXL1, NGS.ASXL2, NGS.BCOR, NGS.CALR, NGS.CBL, NGS.CEBPA, NGS.CREBBP, 
         NGS.CSF3R, NGS.CUX1, NGS.DDX41, NGS.DNMT3A, NGS.ETNK1, NGS.ETV6, NGS.EZH2, 
         NGS.FLT3, NGS.GATA2, NGS.IDH1, NGS.IDH2, NGS.JAK1, NGS.JAK2, NGS.JAK3,
         NGS.KIT, NGS.KRAS, NGS.MPL, NGS.NF1, NGS.NPM1, NGS.NRAS, NGS.PHF6, 
         NGS.PTPN11, NGS.RAD21, NGS.RUNX1, NGS.SETBP1, NGS.SF3B1, NGS.SMC1A, 
         NGS.SRS2, NGS.SRSF2, NGS.STAG1, NGS.STAG2, NGS.SUZ12, NGS.TERT, NGS.TET2, 
         NGS.TP53, NGS.U2AF1, NGS.WT1, NGS.ZRSR2) %>%
  mutate(across(starts_with("NGS."), ~ ifelse(. == "POS", 1, 0))) %>%
  rename_with(~ gsub("^NGS\\.", "", .), starts_with("NGS."))

# Create mutation matrix with genes as rows and samples as columns
mutation_matrix <- t(filtered_metadata_mutations %>%
                       select(-sample_id, -disease_state))

rownames(mutation_matrix) <- colnames(filtered_metadata_mutations %>%
                                        select(-sample_id, -disease_state))
colnames(mutation_matrix) <- filtered_metadata_mutations$sample_id

# Perform clustering on columns
hc_columns <- hclust(dist(t(mutation_matrix), method = "manhattan"))

# Order columns based on clustering
ordered_columns <- colnames(mutation_matrix)[hc_columns$order]
ordered_matrix <- mutation_matrix[, ordered_columns]

# Split the data by disease state
split_data <- split(colnames(ordered_matrix), filtered_metadata_mutations %>% arrange(match(sample_id, colnames(ordered_matrix))) %>% select(disease_state))

# Define color mapping for disease states
disease_state_colors <- c("NewDx" = "#FFA500", "Remission" = "forestgreen", "RelRef" = "#FF0000")

# Calculate the frequency of each mutation (gene) across all samples
mutation_frequencies <- rowSums(mutation_matrix) / ncol(mutation_matrix) 
mutation_percentages <- paste0(round(mutation_frequencies * 100, 0), "%")  

# Create a data frame for frequency annotation
frequency_df <- data.frame(Frequency = mutation_frequencies)
percentage_df <- data.frame(Percentage = mutation_percentages)
rownames(frequency_df) <- rownames(mutation_matrix)
rownames(percentage_df) <- rownames(mutation_matrix)

mutation_filtered <- rownames(frequency_df %>% filter(Frequency > 0.05))
ordered_matrix_filtered <- ordered_matrix[mutation_filtered,]
frequency_df_filtered <- frequency_df  %>% filter(rownames(.) %in% mutation_filtered)
percentage_df_filtered <- percentage_df %>% filter(rownames(.) %in% mutation_filtered)

pdf("./Fig3A.Mutation_Heatmap_filtered.pdf", width = 5, height = 3)
Heatmap(ordered_matrix_filtered,
        name = "Mutation Status",
        border_gp = grid::gpar(col = "black", lty = 1),
        rect_gp = grid::gpar(col = "white", lwd = 0.3),
        col = c("0" = "grey90", "1" = "black"),
        show_row_names = TRUE,
        show_column_names = FALSE,
        row_names_gp = grid::gpar(fontsize = 8),
        column_split = filtered_metadata_mutations %>% arrange(match(sample_id, colnames(ordered_matrix))) %>% select(disease_state),  # Split columns by disease state
        cluster_rows = TRUE,
        show_row_dend = FALSE,
        cluster_columns = FALSE,  # Do not cluster columns
        right_annotation = rowAnnotation(
          Percentage = anno_text(percentage_df_filtered$Percentage, 
                                 gp = gpar(fontsize = 8, col = "black"),
                                 just = "left",
                                 location = unit(0, "cm")),
          Frequency = anno_barplot(frequency_df_filtered$Frequency, 
                                   border = FALSE,
                                   gp = gpar(fill = "#b22222"),
                                   axis_param = list(
                                     at = c(0, 0.1, 0.2),
                                     labels = c("0%", "10%", "20%")
                                   ))
        ),
        show_heatmap_legend = FALSE
)
dev.off()

# Fig3B. Heatmap split cluster ratio/disease states/mutation ----
fcs10k.seurat <- readRDS("fcs10k.seurat.rds")
fcs10k.seurat_myeloid <- readRDS("./fcs10k.seurat_myeloid.rds")
fcs10k.seurat_lymphoid <- readRDS("./fcs10k.seurat_lymphoid.rds")

# Define a vector of genes
genes <- c("NGS.KRAS.NRAS.", "NGS.IDH1.2.",
           "NGS.TP53", "NGS.DNMT3A", "NGS.NPM1", "NGS.FLT3",
           "NGS.ASXL1.2.", "NGS.PTPN11", "NGS.U2AF1",
           "NGS.SRSF2", "NGS.NF1", "NGS.TET2", "NGS.RUNX1", "NGS.JAK1.2.3.")

# Initialize an empty list to store results for each gene
results_list <- list()

# Replace fcs10k.seurat with two objects
objects <- list(fcs10k.seurat_myeloid, fcs10k.seurat_lymphoid)  # Example: replace with your object names

# Loop over each gene
for (gene in genes) {
  # Initialize an empty list to store results from both objects for this gene
  combined_gene_results <- list()
  
  # Loop over each object
  for (obj in objects) {
    # Loop over each disease state and process for Remission
    fcs10k.seurat_compare_Remission <- obj@meta.data %>%
      filter(disease_state %in% c("Healthy", "NewDx", "Remission", "RelRef")[c(3)], !!sym(gene) %in% c("NEG", "POS")) %>%
      type.convert(., as.is = FALSE)
    pos_samples_number_Remission <- fcs10k.seurat_compare_Remission %>%
      filter(!!sym(gene) == "POS") %>%
      select(sample_id) %>%
      distinct() %>%
      nrow()
    fcs10k.seurat_compare_Remission[[gene]] <- factor(fcs10k.seurat_compare_Remission[[gene]], levels = c("POS", "NEG"))
    
    if (pos_samples_number_Remission > 0) {
      propeller_output_remission <- propeller(clusters = fcs10k.seurat_compare_Remission$annotation,
                                              sample = fcs10k.seurat_compare_Remission$sample_id,
                                              group = fcs10k.seurat_compare_Remission[[gene]]) %>%
        as.data.frame()
    } else {
      propeller_output_remission <- data.frame(matrix(NA, nrow = length(levels(fcs10k.seurat_compare_Remission$annotation)),
                                                      ncol = 7,
                                                      dimnames = list(levels(fcs10k.seurat_compare_Remission$annotation),
                                                                      c("BaselineProp.Freq", "PropMean.POS", "PropMean.NEG", "PropRatio", "Tstatistic", "P.Value", "FDR"))))
    }
    
    if (pos_samples_number_Remission < 3) {
      propeller_output_remission$P.Value <- 1
      if (pos_samples_number_Remission < 2) {
        propeller_output_remission$PropRatio <- NA
      }
    }
    
    # Repeat for NewDx
    fcs10k.seurat_compare_NewDx <- obj@meta.data %>%
      filter(disease_state %in% c("Healthy", "NewDx", "Remission", "RelRef")[c(2)], !!sym(gene) %in% c("NEG", "POS")) %>%
      type.convert(., as.is = FALSE)
    pos_samples_number_NewDx <- fcs10k.seurat_compare_NewDx %>%
      filter(!!sym(gene) == "POS") %>%
      select(sample_id) %>%
      distinct() %>%
      nrow()
    fcs10k.seurat_compare_NewDx[[gene]] <- factor(fcs10k.seurat_compare_NewDx[[gene]], levels = c("POS", "NEG"))
    
    if (pos_samples_number_NewDx > 0) {
      propeller_output_NewDx <- propeller(clusters = fcs10k.seurat_compare_NewDx$annotation,
                                          sample = fcs10k.seurat_compare_NewDx$sample_id,
                                          group = fcs10k.seurat_compare_NewDx[[gene]]) %>%
        as.data.frame()
    } else {
      propeller_output_NewDx <- data.frame(matrix(NA, nrow = length(levels(fcs10k.seurat_compare_NewDx$annotation)),
                                                  ncol = 7,
                                                  dimnames = list(levels(fcs10k.seurat_compare_NewDx$annotation),
                                                                  c("BaselineProp.Freq", "PropMean.POS", "PropMean.NEG", "PropRatio", "Tstatistic", "P.Value", "FDR"))))
    }
    
    if (pos_samples_number_NewDx < 3) {
      propeller_output_NewDx$P.Value <- 1
      if (pos_samples_number_NewDx < 2) {
        propeller_output_NewDx$PropRatio <- NA
      }
    }
    
    # Repeat for RelRef
    fcs10k.seurat_compare_RelRef <- obj@meta.data %>%
      filter(disease_state %in% c("Healthy", "NewDx", "Remission", "RelRef")[c(4)], !!sym(gene) %in% c("NEG", "POS")) %>%
      type.convert(., as.is = FALSE)
    pos_samples_number_RelRef <- fcs10k.seurat_compare_RelRef %>%
      filter(!!sym(gene) == "POS") %>%
      select(sample_id) %>%
      distinct() %>%
      nrow()
    fcs10k.seurat_compare_RelRef[[gene]] <- factor(fcs10k.seurat_compare_RelRef[[gene]], levels = c("POS", "NEG"))
    
    if (pos_samples_number_RelRef > 0) {
      propeller_output_RelRef <- propeller(clusters = fcs10k.seurat_compare_RelRef$annotation,
                                           sample = fcs10k.seurat_compare_RelRef$sample_id,
                                           group = fcs10k.seurat_compare_RelRef[[gene]]) %>%
        as.data.frame()
    } else {
      propeller_output_RelRef <- data.frame(matrix(NA, nrow = length(levels(fcs10k.seurat_compare_RelRef$annotation)),
                                                   ncol = 7,
                                                   dimnames = list(levels(fcs10k.seurat_compare_RelRef$annotation),
                                                                   c("BaselineProp.Freq", "PropMean.POS", "PropMean.NEG", "PropRatio", "Tstatistic", "P.Value", "FDR"))))
    }
    if (pos_samples_number_RelRef < 3) {
      propeller_output_RelRef$P.Value <- 1
      if (pos_samples_number_RelRef < 2) {
        propeller_output_RelRef$PropRatio <- NA
      }
    }
    
    # Create ratio tables for each disease state
    Ratio_Remission <- data.frame(Cluster = rownames(propeller_output_remission),
                                  Log2PropRatio = log2(propeller_output_remission$PropRatio),
                                  P.Value = propeller_output_remission$P.Value,
                                  FDR = propeller_output_remission$FDR,
                                  DiseaseState = "Remission",
                                  Gene = gene)
    
    Ratio_NewDx <- data.frame(Cluster = rownames(propeller_output_NewDx),
                              Log2PropRatio = log2(propeller_output_NewDx$PropRatio),
                              P.Value = propeller_output_NewDx$P.Value,
                              FDR = propeller_output_NewDx$FDR,
                              DiseaseState = "NewDx",
                              Gene = gene)
    
    Ratio_RelRef <- data.frame(Cluster = rownames(propeller_output_RelRef),
                               Log2PropRatio = log2(propeller_output_RelRef$PropRatio),
                               P.Value = propeller_output_RelRef$P.Value,
                               FDR = propeller_output_RelRef$FDR,
                               DiseaseState = "RelRef",
                               Gene = gene)
    
    # Combine ratio tables for this object
    Ratio_combined_object <- rbind(Ratio_Remission, Ratio_NewDx, Ratio_RelRef)
    
    # Add the combined results from this object to the combined_gene_results list
    combined_gene_results[[length(combined_gene_results) + 1]] <- Ratio_combined_object
  }
  
  # Combine results from both objects for this gene
  Ratio_combined_gene <- do.call(rbind, combined_gene_results)
  
  # Add the combined results for this gene to the final results list
  results_list[[gene]] <- Ratio_combined_gene
}

# Combine all results into a single data frame
Final_Ratio_combined <- do.call(rbind, results_list)

# Ensure unique row names by creating unique identifiers
Final_Ratio_combined <- Final_Ratio_combined %>%
  group_by(DiseaseState, Gene, Cluster) %>%
  mutate(UniqueID = paste(DiseaseState, Gene, sep = "_")) %>%
  ungroup()

# Prepare data for heatmap
log2prop_matrix <- Final_Ratio_combined %>%
  select(Cluster, UniqueID, Log2PropRatio) %>%
  pivot_wider(names_from = UniqueID, values_from = Log2PropRatio, values_fill = list(Log2PropRatio = NA)) %>%
  column_to_rownames(var = "Cluster")

pvalue_matrix <- Final_Ratio_combined %>%
  select(Cluster, UniqueID, P.Value) %>%
  pivot_wider(names_from = UniqueID, values_from = P.Value, values_fill = list(P.Value = NA)) %>%
  column_to_rownames(var = "Cluster")

# Create significance annotation data
conditional_formatting <- function(x) {
  if (is.na(x)) {
    return('n.a.')
  } else if (x < 0.0001) {
    return('***')
  } else if (x < 0.001) {
    return('**')
  } else if (x < 0.05) {
    return('*')
  } else {
    return('')
  }
}

annotation_df <- apply(pvalue_matrix, c(1, 2), conditional_formatting)


disease_state_anno <- sub("_.*", "", colnames(log2prop_matrix)) %>%
  factor(levels = c("NewDx", "RelRef", "Remission"))
mut_anno <- sub("^[^.]*\\.", "", colnames(log2prop_matrix))

cluster_anno <- sapply(rownames(log2prop_matrix), function(Cluster) {
  if(Cluster %in% levels(fcs10k.seurat_myeloid$annotation)) {
    return("Myeloid")
  } else if(Cluster %in% levels(fcs10k.seurat_lymphoid$annotation)) {
    return("Lymphoid")
  } else {
    return(NA)
  }
}) %>% factor(levels = c("Myeloid", "Lymphoid"))

# Remove NA columns
not_all_na_cols <- !sapply(log2prop_matrix, function(col) all(is.na(col)))
log2prop_matrix <- log2prop_matrix[,not_all_na_cols]
annotation_df <- annotation_df[,not_all_na_cols]
disease_state_anno <- disease_state_anno[not_all_na_cols]
mut_anno <- mut_anno[not_all_na_cols]
mut_anno <- gsub("\\.$", "", gsub("\\.(?=[^$])", "/", mut_anno, perl = TRUE))
mut_anno <- paste0(" ", mut_anno, " ")
mut_anno <- factor(mut_anno, levels = unique(mut_anno))
unique_colors <- c("#1E90FF", "#B22222", "#008000", "#6A3D9A", "#FF7F00", "#FFD700", "#87CEEB", "#FB9A99", "#98FB98", "#00CED1", "#CAB2D6", "#FDBF6F", "#BEBEBE", "#F0E68C")
colors_assigned <- unique_colors[mut_anno]
colors_assigned <- adjustcolor(colors_assigned, alpha.f = 0.5)


# Create heatmaps for each gene and combine them
heatmap <- Heatmap(
  log2prop_matrix,
  na_col = "grey90",
  height = unit(5, "mm")*nrow(log2prop_matrix),
  width = unit(5, "mm")*ncol(log2prop_matrix),
  name = paste("Log2 Proportion Ratio\n(Mutated/WT)", sep = ""),
  border_gp = grid::gpar(col = "black", lty = 1),
  rect_gp = grid::gpar(col = "white", lwd = 1),
  col = colorRamp2(c(min(log2prop_matrix, na.rm = TRUE), 0, max(log2prop_matrix, na.rm = TRUE)), c("blue", "white", "red")),
  cluster_rows = TRUE,
  cluster_columns = TRUE,
  clustering_distance_columns = "manhattan",
  show_row_names = TRUE,
  show_column_names = FALSE,
  column_split = disease_state_anno,
  row_split = cluster_anno,
  row_names_gp = gpar(fontsize = 10),
  top_annotation = ComplexHeatmap::HeatmapAnnotation(Mutation = anno_text(mut_anno,
                                                                          rot = 90, gp = gpar(fontsize = 8, cex = 1,
                                                                                              col = "black", border = "black",
                                                                                              fill = colors_assigned
                                                                          ))),
  cell_fun = function(j, i, x, y, width, height, fill) {
    if(annotation_df[i, j] != "n.s.")
      grid.text(annotation_df[i, j], x, y, gp = gpar(fontsize = 10))
  }
)
pdf("./Fig3B.Heatmap_split_cluster_ratio_mutation_disease_state.pdf", width = 12, height = 6) 
print(heatmap)
dev.off()



# Fig3C-G.Proportion myeloid mutations boxplot----
fcs10k.seurat <- readRDS("./fcs10k.seurat_myeloid.rds")

props <- getTransformedProps(fcs10k.seurat$annotation, fcs10k.seurat$sample_id, transform = "logit")
Proportions <- as.vector(t(props$Proportions))
Samples <- rep(colnames(props$Proportions), nrow(props$Proportions))
Samples <- factor(Samples, levels = unique(fcs10k.seurat$sample_id))
Cluster <- rep(rownames(props$Proportions), each = ncol(props$Proportions))
Cluster <- factor(Cluster, levels = c("CD4+Tm", "CD4+Tn", "CD8+Tn", "CD8+Tm", "T-cell.GPR56+", "NK-cells.CD56dim", "NK-cells.CD56bright", "B-cells", "CD64+", "CD45_low", "CD71+", "CD34+", "CD34+CD90+", "CD123+", "CD38+"))

# Match rows based on sample ID
matched_rows <- fcs10k.seurat@meta.data[fcs10k.seurat$sample_id %in% Samples, ]

disease_state_vector <- sapply(Samples, function(x) {
  matched_values <- matched_rows[, "disease_state"][matched_rows$sample_id == x]
  if (length(matched_values) > 0) matched_values[1] else NA
})

plot_mut <- function(group_col = "NGS.TP53",
                     cluster = "CD71+", 
                     disease_state_select = "RelRef",
                     proportion_col = "Proportions",
                     colors = c("#1E90FF", "#B22222", "#008000", "#6A3D9A", "#FF7F00")){
  # Create the grouping vector based on group_col
  grouping_vector <- sapply(Samples, function(x) {
    matched_values <- matched_rows[, group_col][matched_rows$sample_id == x]
    if (length(matched_values) > 0) matched_values[1] else NA
  })
  
  # Prepare the data frame for plotting
  dataframe <- data.frame(Samples = Samples, Proportions = Proportions,
                          Cluster = Cluster, Disease_State = disease_state_vector,
                          group_col = grouping_vector)
  dataframe$group_col <- factor(dataframe$group_col, levels = c("H", "NEG", "POS"))
  dataframe$group_col[is.na(dataframe$group_col)] <- "H"
  colnames(dataframe)[colnames(dataframe) == "group_col"] <- group_col
  
  fcs10k.seurat_compare<- fcs10k.seurat@meta.data %>%
    filter(disease_state %in% disease_state_select, !!sym(group_col) %in% c("NEG", "POS")) %>%
    type.convert(., as.is = FALSE)
  
  propeller_compare <- propeller(clusters = fcs10k.seurat_compare %>%
                                   pull(annotation),
                                 sample = fcs10k.seurat_compare %>%
                                   pull(sample_id),
                                 group = fcs10k.seurat_compare %>%
                                   pull(!!sym(group_col))) %>%
    as.data.frame() %>% filter(rownames(.) == cluster)
  
  dataframe <- dplyr::filter(dataframe, Cluster == cluster & Disease_State == disease_state_select)
  df_p_val <- dataframe %>%
    mutate(!!sym(group_col) := factor(!!sym(group_col), levels = unique(!!sym(group_col)))) %>%
    dplyr::select(!!sym(proportion_col), !!sym(group_col)) %>%
    type.convert(., as.is = FALSE) %>%
    #rstatix::t_test(as.formula(paste0(proportion_col, " ~ ", group_col))) %>%  # Perform t-test
    rstatix::wilcox_test(as.formula(paste0(proportion_col, " ~ ", group_col))) %>%
    rstatix::adjust_pvalue(p.col = "p", method = "bonferroni") %>%  # Adjust p-value
    rstatix::add_significance(p.col = "p.adj") %>%  # Add significance
    rstatix::add_xy_position(x = group_col, dodge = 0.8)  # Add xy position for plotting
  
  df_p_val$p <- sprintf("%.2e", propeller_compare$P.Value)
  df_p_val$p.adj <- sprintf("%.2e", propeller_compare$FDR)
  
  df_p_val$y.position <- df_p_val$y.position + 0.1 * (max(dataframe[[`proportion_col`]]) - min(dataframe[[`proportion_col`]]))
  
  p <- ggplot(data = dataframe) +
    geom_boxplot(mapping = aes(x = !!sym(group_col), y = !!sym(`proportion_col`),
                               color = !!sym(group_col)), outlier.alpha = 0, alpha = 0.7) +
    geom_jitter(mapping = aes(x = !!sym(group_col), y = !!sym(`proportion_col`),
                              label = rownames(dataframe), color = !!sym(group_col)),
                width = 0.2, shape = 20, size = 2, alpha = 0.5, stroke = 1) +
    labs(title = paste0(gsub("NGS.", "", group_col) ," mutated AML\n", disease_state_select),
         y= paste0(`cluster`, ": proportion in Myeloid compartment"), x = element_blank()) +
    theme_classic(base_size = 10) +
    theme(plot.margin = margin(0.5,0.5,0.5,0.5, "cm"),
          legend.position= "none",
          axis.text.x = element_text(angle = 45, hjust = 1),
          axis.title.y = element_text(size = 10)) +
    ggprism::add_pvalue(df_p_val, xmin = "xmin", xmax = "xmax",
                        label = "p = {p}", tip.length = 0,
                        #step.group.by = group_col,
                        step.increase = 0.04) +  ## p = "p.adj.signif"
    #Specify colours
    scale_colour_manual(values=colors)
  
  plot(p)
}

pdf("./Fig3C-G.Proportions_myeloid_boxplot.pdf", width = 3, height = 3.7) 
plot_mut(group_col = "NGS.TP53",
         cluster = "CD71+", 
         disease_state_select = "RelRef",
         proportion_col = "Proportions",
         colors = c("#1E90FF", "#B22222", "#008000", "#6A3D9A", "#FF7F00"))
plot_mut(group_col = "NGS.DNMT3A",
         cluster = "CD34+", 
         disease_state_select = "NewDx",
         proportion_col = "Proportions",
         colors = c("#1E90FF", "#B22222", "#008000", "#6A3D9A", "#FF7F00"))
plot_mut(group_col = "NGS.DNMT3A",
         cluster = "CD123+", 
         disease_state_select = "RelRef",
         proportion_col = "Proportions",
         colors = c("#1E90FF", "#B22222", "#008000", "#6A3D9A", "#FF7F00"))
plot_mut(group_col = "NGS.DNMT3A",
         cluster = "CD45_low", 
         disease_state_select = "Remission",
         proportion_col = "Proportions",
         colors = c("#1E90FF", "#B22222", "#008000", "#6A3D9A", "#FF7F00"))
dev.off()

# Fig3H-L.Proportion lymphoid mutations boxplot----
fcs10k.seurat <- readRDS("./fcs10k.seurat_lymphoid.rds")

props <- getTransformedProps(fcs10k.seurat$annotation, fcs10k.seurat$sample_id, transform = "logit")
props$Proportions <- props$Proportions[, colSums(is.na(props$Proportions)) < nrow(props$Proportions)]
Proportions <- as.vector(t(props$Proportions))
Samples <- rep(colnames(props$Proportions), nrow(props$Proportions))
Samples <- factor(Samples, levels = colnames(props$Proportions))
Cluster <- rep(rownames(props$Proportions), each = ncol(props$Proportions))
Cluster <- factor(Cluster, levels = c("CD4+Tm", "CD4+Tn", "CD8+Tn", "CD8+Tm", "T-cell.GPR56+", "NK-cells.CD56dim", "NK-cells.CD56bright", "B-cells", "CD64+", "CD45_low", "CD71+", "CD34+", "CD34+CD90+", "CD123+", "CD38+"))

# Match rows based on sample ID
matched_rows <- fcs10k.seurat@meta.data[fcs10k.seurat$sample_id %in% levels(Samples), ]
matched_rows$sample_id <- factor(matched_rows$sample_id, levels = levels(Samples))

disease_state_vector <- sapply(Samples, function(x) {
  matched_values <- matched_rows[, "disease_state"][matched_rows$sample_id == x]
  if (length(matched_values) > 0) matched_values[1] else NA
})

plot_mut <- function(group_col = "NGS.TP53",
                     cluster = "CD8+Tm", 
                     disease_state_select = "RelRef",
                     proportion_col = "Proportions",
                     colors = c("#1E90FF", "#B22222", "#008000", "#6A3D9A", "#FF7F00")){
  # Create the grouping vector based on group_col
  grouping_vector <- sapply(Samples, function(x) {
    matched_values <- matched_rows[, group_col][matched_rows$sample_id == x]
    if (length(matched_values) > 0) matched_values[1] else NA
  })
  
  # Prepare the data frame for plotting
  dataframe <- data.frame(Samples = Samples, Proportions = Proportions,
                          Cluster = Cluster, Disease_State = disease_state_vector,
                          group_col = grouping_vector)
  dataframe$group_col <- factor(dataframe$group_col, levels = c("H", "NEG", "POS"))
  dataframe$group_col[is.na(dataframe$group_col)] <- "H"
  colnames(dataframe)[colnames(dataframe) == "group_col"] <- group_col
  
  fcs10k.seurat_compare<- fcs10k.seurat@meta.data %>%
    filter(disease_state %in% disease_state_select, !!sym(group_col) %in% c("NEG", "POS")) %>%
    type.convert(., as.is = FALSE)
  
  propeller_compare <- propeller(clusters = fcs10k.seurat_compare %>%
                                   pull(annotation),
                                 sample = fcs10k.seurat_compare %>%
                                   pull(sample_id),
                                 group = fcs10k.seurat_compare %>%
                                   pull(!!sym(group_col))) %>%
    as.data.frame() %>% filter(rownames(.) == cluster)
  
  dataframe <- dplyr::filter(dataframe, Cluster == cluster & Disease_State == disease_state_select)
  df_p_val <- dataframe %>%
    mutate(!!sym(group_col) := factor(!!sym(group_col), levels = unique(!!sym(group_col)))) %>%
    dplyr::select(!!sym(proportion_col), !!sym(group_col)) %>%
    type.convert(., as.is = FALSE) %>%
    #rstatix::t_test(as.formula(paste0(proportion_col, " ~ ", group_col))) %>%  # Perform t-test
    rstatix::wilcox_test(as.formula(paste0(proportion_col, " ~ ", group_col))) %>%
    rstatix::adjust_pvalue(p.col = "p", method = "bonferroni") %>%  # Adjust p-value
    rstatix::add_significance(p.col = "p.adj") %>%  # Add significance
    rstatix::add_xy_position(x = group_col, dodge = 0.8)  # Add xy position for plotting
  
  df_p_val$p <- sprintf("%.2e", propeller_compare$P.Value)
  df_p_val$p.adj <- sprintf("%.2e", propeller_compare$FDR)
  
  df_p_val$y.position <- df_p_val$y.position + 0.1 * (max(dataframe[[`proportion_col`]]) - min(dataframe[[`proportion_col`]]))
  
  p <- ggplot(data = dataframe) +
    geom_boxplot(mapping = aes(x = !!sym(group_col), y = !!sym(`proportion_col`),
                               color = !!sym(group_col)), outlier.alpha = 0, alpha = 0.7) +
    geom_jitter(mapping = aes(x = !!sym(group_col), y = !!sym(`proportion_col`),
                              label = rownames(dataframe), color = !!sym(group_col)),
                width = 0.2, shape = 20, size = 2, alpha = 0.5, stroke = 1) +
    labs(title = paste0(gsub("NGS.", "", group_col) ," mutated AML\n", disease_state_select),
         y= paste0(`cluster`, ": proportion in Lymphoid compartment"), x = element_blank()) +
    theme_classic(base_size = 10) +
    theme(plot.margin = margin(0.5,0.5,0.5,0.5, "cm"),
          legend.position= "none",
          axis.text.x = element_text(angle = 45, hjust = 1),
          axis.title.y = element_text(size = 10)) +
    ggprism::add_pvalue(df_p_val, xmin = "xmin", xmax = "xmax",
                        label = "p = {p}", tip.length = 0,
                        #step.group.by = group_col,
                        step.increase = 0.04) +  ## p = "p.adj.signif"
    #Specify colours
    scale_colour_manual(values=colors)
  
  plot(p)
}

pdf("./Fig3H-L.Proportions_lymphoid_boxplot.pdf", width = 3, height = 3.7) 
plot_mut(group_col = "NGS.TP53",
         cluster = "CD8+Tm", 
         disease_state_select = "RelRef",
         proportion_col = "Proportions",
         colors = c("#1E90FF", "#B22222", "#008000", "#6A3D9A", "#FF7F00"))
plot_mut(group_col = "NGS.NPM1",
         cluster = "B-cells", 
         disease_state_select = "RelRef",
         proportion_col = "Proportions",
         colors = c("#1E90FF", "#B22222", "#008000", "#6A3D9A", "#FF7F00"))
plot_mut(group_col = "NGS.NPM1",
         cluster = "CD4+Tm", 
         disease_state_select = "RelRef",
         proportion_col = "Proportions",
         colors = c("#1E90FF", "#B22222", "#008000", "#6A3D9A", "#FF7F00"))
plot_mut(group_col = "NGS.NPM1",
         cluster = "CD8+Tm", 
         disease_state_select = "RelRef",
         proportion_col = "Proportions",
         colors = c("#1E90FF", "#B22222", "#008000", "#6A3D9A", "#FF7F00"))
plot_mut(group_col = "NGS.NPM1",
         cluster = "NK-cells.CD56bright", 
         disease_state_select = "Remission",
         proportion_col = "Proportions",
         colors = c("#1E90FF", "#B22222", "#008000", "#6A3D9A", "#FF7F00"))
plot_mut(group_col = "NGS.KRAS.NRAS.",
         cluster = "NK-cells.CD56dim", 
         disease_state_select = "Remission",
         proportion_col = "Proportions",
         colors = c("#1E90FF", "#B22222", "#008000", "#6A3D9A", "#FF7F00"))
dev.off()
