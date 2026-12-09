  ## Data Availability
  Raw sequencing reads and processed expression matrices have been deposited in [DDBJ / DRR] under accession number **[PRJDB46360]**.


# ==============================================================================
# Single-cell RNA-seq (RamDA-seq) Analysis for Figure 6
# ==============================================================================

library(Seurat)
library(slingshot)
library(SingleCellExperiment)
library(dplyr)
library(ggplot2)
library(patchwork)
library(RColorBrewer)
library(scales)

# Create output directory if it does not exist
dir.create("results", showWarnings = FALSE)

# ------------------------------------------------------------------------------
# 1. Load Data & Create Seurat Object
# ------------------------------------------------------------------------------
# Load processed gene-by-cell count matrix (replace path with local data directory)
df <- read.csv("data/count_matrix.csv", row.names = 1, header = TRUE)

se <- CreateSeuratObject(
  counts = df,
  project = "Salivary_SNAI2",
  min.cells = 1,
  min.features = 200
)

# ------------------------------------------------------------------------------
# 2. Normalization, Dimensionality Reduction & Clustering
# ------------------------------------------------------------------------------
se <- NormalizeData(se, normalization.method = "LogNormalize", scale.factor = 10000)
se <- FindVariableFeatures(se, selection.method = "vst", nfeatures = 2000)

all.genes <- rownames(se)
se <- ScaleData(se, features = all.genes)
se <- RunPCA(se, features = VariableFeatures(object = se))

# Graph-based clustering and UMAP (dims = 1:15, resolution = 0.5 -> 7 clusters)
se <- FindNeighbors(se, dims = 1:15)
se <- FindClusters(se, resolution = 0.5)
se <- RunUMAP(se, dims = 1:15)

# ------------------------------------------------------------------------------
# 3. Cluster Annotation (Excluding SNAI2 from Marker Selection)
# ------------------------------------------------------------------------------
# Harmonized cluster assignments (Clusters 0-6)
# Myoepithelial identity defined by ACTA2, MYH11, and CNN1 (SNAI2 excluded)
Idents(se) <- "seurat_clusters"

new_cluster_ids <- c(
  "0" = "Basal",         # KRT5, KRT14
  "1" = "Cycling",       # MKI67
  "2" = "Myoepithelial", # ACTA2, MYH11, CNN1
  "3" = "Neural",        # DCX, GPM6A, ASTN1
  "4" = "Luminal",       # EPCAM, KRT19
  "5" = "Squamous",      # FLG, SBSN
  "6" = "Melanocyte"     # TYR, TYRP1, PMEL
)

se <- RenameIdents(se, new_cluster_ids)
cell_levels <- c("Cycling", "Basal", "Luminal", "Squamous", "Myoepithelial", "Neural", "Melanocyte")
se$cell_type <- factor(Idents(se), levels = cell_levels)
Idents(se) <- "cell_type"

# Standardize condition metadata (control vs. dox)
cond_candidates <- colnames(se@meta.data)[sapply(se@meta.data, function(x) any(grepl("control|dox", x, ignore.case = TRUE)))]
group_col <- if (length(cond_candidates) > 0) cond_candidates[1] else "orig.ident"
se$condition_group <- factor(
  ifelse(grepl("dox", as.character(se@meta.data[[group_col]]), ignore.case = TRUE), "dox", "control"),
  levels = c("control", "dox")
)

# ------------------------------------------------------------------------------
# 4. Figure 6A: UMAP Visualization & Canonical Marker DotPlot
# ------------------------------------------------------------------------------
cell_colors <- setNames(brewer.pal(7, "Set2"), cell_levels)

p_umap <- DimPlot(
  se,
  reduction = "umap",
  group.by = "cell_type",
  cols = cell_colors,
  label = TRUE,
  label.size = 4.5,
  repel = TRUE,
  label.box = FALSE,
  pt.size = 0.8
) +
  NoLegend() +
  ggtitle("Cell Type Annotation") +
  theme(plot.title = element_text(hjust = 0.5, face = "bold"))

final_markers <- intersect(
  c(
    "MKI67", "TOP2A",                 # Cycling
    "NDRG1", "KRT5", "KRT14",         # Basal
    "MUC5AC", "CEACAM6", "EPCAM", "KRT19", # Luminal
    "FLG", "SBSN",                    # Squamous
    "ACTA2", "MYH11", "CNN1",         # Myoepithelial
    "DCX", "GPM6A", "ASTN1",          # Neural
    "TYR", "TYRP1", "PMEL"            # Melanocyte
  ),
  rownames(se)
)

p_markers <- DotPlot(
  se,
  features = final_markers,
  group.by = "cell_type",
  cols = c("lightgrey", "blue"),
  dot.scale = 6.5
) +
  RotatedAxis() +
  labs(x = "Marker Genes", y = "Cell Type") +
  theme(
    axis.text.x = element_text(size = 10, face = "italic"),
    axis.text.y = element_text(size = 11, face = "bold")
  )

# ------------------------------------------------------------------------------
# 5. Figure 6B & 6D: Gene Expression Comparison (Control vs. Dox)
# ------------------------------------------------------------------------------
target_clusters <- c("Basal", "Myoepithelial", "Luminal")
se_sub <- subset(se, idents = target_clusters)
se_sub$cell_type <- factor(Idents(se_sub), levels = target_clusters)

se_sub$cell_cond <- factor(
  paste0(se_sub$cell_type, "_", se_sub$condition_group),
  levels = as.vector(t(outer(target_clusters, c("control", "dox"), paste, sep = "_")))
)

# Salivary gland differentiation markers
diff_genes <- intersect(
  c("ACTA2", "CNN1", "KIT", "KRT7", "CEACAM6", "AQP5", "MUC5B", "KRT19"),
  rownames(se_sub)
)

p_diff <- DotPlot(
  se_sub,
  features = diff_genes,
  group.by = "cell_cond",
  col.min = -1.5,
  col.max = 1.5,
  dot.scale = 8
) +
  scale_color_gradient2(
    low = "#2166AC",
    mid = "#F7F7F7",
    high = "#B2182B",
    midpoint = 0,
    limits = c(-1.5, 1.5),
    oob = scales::squish
  ) +
  RotatedAxis() +
  labs(title = "Salivary Gland Differentiation Markers", x = "Genes", y = "Cell Type & Condition") +
  theme(
    plot.title = element_text(hjust = 0.5, face = "bold"),
    axis.text.x = element_text(size = 11, face = "italic"),
    axis.text.y = element_text(size = 11, face = "bold"),
    panel.grid.major = element_line(color = "grey92", linewidth = 0.4)
  )

# SNAI2 repressed target genes
genes_repressed <- intersect(
  c("SNAI2", "CDH1", "EPCAM", "CLDN1", "CLDN4", "CLDN7", "OCLN", "DSP", "PKP1", "KRT5", "KRT14"),
  rownames(se_sub)
)

p_targets <- DotPlot(
  se_sub,
  features = genes_repressed,
  group.by = "cell_cond",
  col.min = -1.5,
  col.max = 1.5,
  dot.scale = 8
) +
  scale_color_gradient2(
    low = "#2166AC",
    mid = "#F7F7F7",
    high = "#B2182B",
    midpoint = 0,
    limits = c(-1.5, 1.5),
    oob = scales::squish
  ) +
  RotatedAxis() +
  labs(title = "SNAI2 Direct Repressed Targets", x = "Genes", y = "Cell Type & Condition") +
  theme(
    plot.title = element_text(hjust = 0.5, face = "bold"),
    axis.text.x = element_text(size = 11, face = "italic"),
    axis.text.y = element_text(size = 11, face = "bold"),
    panel.grid.major = element_line(color = "grey92", linewidth = 0.4)
  )

# ------------------------------------------------------------------------------
# 6. Trajectory Inference (Slingshot: Control vs. Dox)
# ------------------------------------------------------------------------------
# Main epithelial & neural lineages (excluding Melanocyte)
sub_dox_main <- subset(se, subset = condition_group == "dox" & cell_type != "Melanocyte")
sub_dox_main$cell_type <- droplevels(factor(sub_dox_main$cell_type))
end_main <- intersect(c("Luminal", "Myoepithelial", "Squamous", "Neural"), levels(sub_dox_main$cell_type))

sce_main <- as.SingleCellExperiment(sub_dox_main)
sce_main <- slingshot(
  sce_main,
  clusterLabels = "cell_type",
  reducedDim = "UMAP",
  start.clus = "Cycling",
  end.clus = end_main,
  approx_points = 100
)

curves_main <- slingCurves(sce_main, as.df = TRUE)
colnames(curves_main)[1:2] <- c("UMAP_1", "UMAP_2")
curves_main$Lineage <- paste0("Main_", curves_main$Lineage)

left_lins <- curves_main %>%
  group_by(Lineage) %>%
  slice_tail(n = 1) %>%
  ungroup() %>%
  filter(UMAP_1 <= 5) %>%
  pull(Lineage)

curves_ctrl <- curves_main %>% filter(Lineage %in% left_lins)

# Additional Melanocyte lineage under Dox condition
sub_dox_all <- subset(se, subset = condition_group == "dox")
sub_dox_all$cell_type <- droplevels(factor(sub_dox_all$cell_type))
end_all <- intersect(c("Luminal", "Myoepithelial", "Squamous", "Neural", "Melanocyte"), levels(sub_dox_all$cell_type))

sce_all <- as.SingleCellExperiment(sub_dox_all)
sce_all <- slingshot(
  sce_all,
  clusterLabels = "cell_type",
  reducedDim = "UMAP",
  start.clus = "Cycling",
  end.clus = end_all,
  approx_points = 100
)

curves_all_dox <- slingCurves(sce_all, as.df = TRUE)
colnames(curves_all_dox)[1:2] <- c("UMAP_1", "UMAP_2")
curves_all_dox$Lineage <- paste0("Mel_", curves_all_dox$Lineage)

mel_lin <- curves_all_dox %>%
  group_by(Lineage) %>%
  slice_tail(n = 1) %>%
  ungroup() %>%
  filter(UMAP_2 < -12) %>%
  pull(Lineage)

curves_mel <- curves_all_dox %>% filter(Lineage %in% mel_lin)
curves_dox <- bind_rows(curves_main, curves_mel)

# Plot trajectory panels for Control and Dox
umap_all <- as.data.frame(Embeddings(se, "umap"))
colnames(umap_all) <- c("UMAP_1", "UMAP_2")
umap_all$cell_type <- factor(se$cell_type, levels = cell_levels)
umap_all$condition_group <- se$condition_group

xlim_range <- range(umap_all$UMAP_1) + c(-0.5, 0.5)
ylim_range <- range(umap_all$UMAP_2) + c(-0.5, 0.5)

pal <- scales::hue_pal()(length(cell_levels))
names(pal) <- cell_levels

cyc_df <- umap_all %>% filter(cell_type == "Cycling")
q_y <- quantile(cyc_df$UMAP_2, probs = 0.15)
start_pt <- cyc_df %>%
  filter(UMAP_2 <= quantile(UMAP_2, probs = 0.25)) %>%
  summarise(UMAP_1 = median(UMAP_1), UMAP_2 = q_y)

make_traj_panel <- function(cond_name, curve_df) {
  df_sub <- umap_all %>% filter(condition_group == cond_name)
  
  ggplot(df_sub, aes(x = UMAP_1, y = UMAP_2)) +
    geom_point(aes(color = cell_type), size = 0.9, alpha = 0.85, show.legend = TRUE) +
    geom_path(
      data = curve_df,
      aes(x = UMAP_1, y = UMAP_2, group = Lineage),
      color = "black",
      linewidth = 0.9,
      arrow = arrow(length = unit(0.2, "cm"), type = "closed")
    ) +
    geom_point(
      data = start_pt,
      aes(x = UMAP_1, y = UMAP_2),
      shape = 21,
      fill = "white",
      color = "black",
      size = 4,
      stroke = 1.5
    ) +
    geom_text(
      data = start_pt,
      aes(x = UMAP_1, y = UMAP_2, label = "Start"),
      hjust = -0.25,
      vjust = 0.5,
      fontface = "bold",
      size = 4
    ) +
    scale_color_manual(values = pal, limits = cell_levels, drop = FALSE) +
    coord_cartesian(xlim = xlim_range, ylim = ylim_range) +
    theme_classic() +
    labs(title = cond_name, color = "Cell Type") +
    theme(plot.title = element_text(hjust = 0.5, face = "bold", size = 13))
}

p_ctrl <- make_traj_panel("control", curves_ctrl)
p_dox  <- make_traj_panel("dox", curves_dox)

p_trajectory <- (p_ctrl | p_dox) + plot_layout(guides = "collect")

# ------------------------------------------------------------------------------
# 7. Save Figures
# ------------------------------------------------------------------------------
ggsave("results/Fig6A_UMAP.pdf", plot = p_umap, width = 6.0, height = 5.0)
ggsave("results/Fig6A_Markers_DotPlot.pdf", plot = p_markers, width = 8.0, height = 4.5)
ggsave("results/Fig6B_DiffMarkers_DotPlot.pdf", plot = p_diff, width = 6.5, height = 4.5)
ggsave("results/Fig6D_RepressedTargets_DotPlot.pdf", plot = p_targets, width = 7.5, height = 4.5)
ggsave("results/Fig6_Trajectory.pdf", plot = p_trajectory, width = 10.0, height = 4.8)
