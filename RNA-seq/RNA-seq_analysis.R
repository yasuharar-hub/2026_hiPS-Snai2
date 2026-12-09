## Data Availability
Raw sequencing reads and processed expression matrices have been deposited in [DDBJ / DRR] under accession number **[PRJDB46355]**.

==============================================================================
  Bulk RNA-seq Downstream Analysis & Visualization Pipeline
Figures: Dimensionality Reduction (PCA), Volcano Plot,
DEG Bar Plot, Polarity/Adhesion Heatmap, and GO Enrichment
Input: Expression Browser.xlsx
==============================================================================

library(readxl) 
library(dplyr) 
library(tidyr) 
library(tibble) 
library(ggplot2) 
library(ggrepel) 
library(pheatmap) 
library(viridis) 
library(clusterProfiler) 
library(org.Hs.eg.db)

# Create output directory if it does not exist
dir.create("results", showWarnings = FALSE)

#Set input file path (place "Expression Browser.xlsx" in the working directory)
file_path <- "Expression Browser.xlsx" df_full <- read_excel(file_path, sheet = 1) gene_col <- colnames(df_full)[1]

#Helper function to extract DEGs (P-value < 0.05 & |log2FC| >= cutoff)
extract_degs <- function(df, comp_name, lfc_cut = 1.0, p_cut = 0.05) { lfc_col <- paste0(comp_name, " - Log fold change") raw_col <- paste0(comp_name, " - P-value")

res <- data.frame( Gene = as.character(df[[1]]), log2FC = as.numeric(df[[lfc_col]]), Pval = as.numeric(df[[raw_col]]), stringsAsFactors = FALSE ) %>% dplyr::filter(!is.na(Gene), !is.na(log2FC), !is.na(Pval)) %>% dplyr::distinct(Gene, .keep_all = TRUE)

list( table = res, up = res %>% dplyr::filter(Pval < p_cut, log2FC >= lfc_cut) %>% dplyr::pull(Gene), down = res %>% dplyr::filter(Pval < p_cut, log2FC <= -lfc_cut) %>% dplyr::pull(Gene), bg = res$Gene ) }

==============================================================================
  1. Dimensionality Reduction (PCA)
==============================================================================
tpm_cols <- grep("TPM$", colnames(df_full), value = TRUE) tpm_mat <- df_full %>% dplyr::select(all_of(c(gene_col, tpm_cols))) %>% dplyr::distinct(!!sym(gene_col), .keep_all = TRUE) %>% tibble::column_to_rownames(gene_col) %>% as.matrix()

#Filter low-expression genes and apply log2(TPM + 1) transformation
tpm_filt <- tpm_mat[rowSums(tpm_mat > 1) >= 2, ] log_tpm <- log2(tpm_filt + 1)

pca_res <- prcomp(t(log_tpm), scale. = TRUE) var_exp <- round(100 * (pca_res$sdev^2 / sum(pca_res$sdev^2)), 1)

pca_df <- as.data.frame(pca_res$x) %>% tibble::rownames_to_column("Sample") %>% dplyr::mutate(Group = gsub("_[0-9]+.*$| - TPM$", "", Sample))

p_pca <- ggplot(pca_df, aes(x = PC1, y = PC2, color = Group, fill = Group)) + stat_ellipse(geom = "polygon", alpha = 0.15, level = 0.75, show.legend = FALSE) + geom_point(size = 4, alpha = 0.9) + geom_text_repel(aes(label = Sample), size = 3.2, show.legend = FALSE) + labs( title = "PCA of Bulk RNA-seq Transcriptomes", x = paste0("PC1 (", var_exp[1], "%)"), y = paste0("PC2 (", var_exp[2], "%)") ) + theme_bw(base_size = 12) + theme(plot.title = element_text(face = "bold"))

ggsave("results/Fig_PCA.pdf", plot = p_pca, width = 6.5, height = 5.2)

==============================================================================
  2. Volcano Plot (d60_dox40 vs. d60_Ctrl)
==============================================================================
deg_60 <- extract_degs(df_full, "Snai2 vs. Ctrl_d60", lfc_cut = 1.0, p_cut = 0.05) deg_80 <- extract_degs(df_full, "Snai2 vs. Ctrl_d80", lfc_cut = 1.0, p_cut = 0.05)

vol_df <- deg_60$table %>% dplyr::mutate( negLog10P = -log10(pmax(Pval, 1e-300)), Status = dplyr::case_when( Pval < 0.05 & log2FC >= 1.0 ~ "Upregulated", Pval < 0.05 & log2FC <= -1.0 ~ "Downregulated", TRUE ~ "Not Significant" ) )

highlight_genes <- c("SNAI2", "CDH1", "CTNNB1", "ITGA5", "ITGA6", "ITGB4", "CRB3", "PARD3", "SCRIB")

p_volcano <- ggplot(vol_df, aes(x = log2FC, y = negLog10P, color = Status)) + geom_point(alpha = 0.65, size = 1.6) + geom_vline(xintercept = c(-1, 1), linetype = "dashed", color = "grey40") + geom_hline(yintercept = -log10(0.05), linetype = "dashed", color = "grey40") + geom_text_repel( data = vol_df %>% dplyr::filter(Gene %in% highlight_genes), aes(label = Gene), color = "black", fontface = "italic", size = 3.5, max.overlaps = 20 ) + scale_color_manual(values = c("Upregulated" = "#D55E00", "Downregulated" = "#0072B2", "Not Significant" = "grey75")) + labs( title = "Volcano Plot: d60_dox40 vs. d60_Ctrl", x = "log2 Fold Change", y = "-log10(P-value)" ) + theme_bw(base_size = 12) + theme(plot.title = element_text(face = "bold"))

ggsave("results/Fig_Volcano_d60.pdf", plot = p_volcano, width = 6.8, height = 5.5)

==============================================================================
  3. Horizontal Bar Plot of DEG Counts (d60 and d80)
==============================================================================
bar_df <- data.frame( Condition = rep(c("d60 (d60_dox40 vs. Ctrl)", "d80 (d80_dox60 vs. Ctrl)"), each = 2), Direction = rep(c("Upregulated", "Downregulated"), times = 2), Count = c(length(deg_60$up), -length(deg_60$down), length(deg_80$up), -length(deg_80$down)) )

p_bar <- ggplot(bar_df, aes(x = Condition, y = Count, fill = Direction)) + geom_bar(stat = "identity", width = 0.55) + geom_hline(yintercept = 0, color = "black", linewidth = 0.6) + geom_text(aes(label = abs(Count), hjust = ifelse(Count >= 0, -0.25, 1.25)), size = 4, fontface = "bold") + coord_flip() + scale_fill_manual(values = c("Upregulated" = "#D55E00", "Downregulated" = "#0072B2")) + scale_y_continuous(limits = c(-max(abs(bar_df$Count)) * 1.25, max(abs(bar_df$Count)) * 1.25), labels = abs) + labs(title = "Number of Differentially Expressed Genes (P < 0.05, |log2FC| >= 1)", x = "", y = "Number of Genes") + theme_bw(base_size = 12) + theme(plot.title = element_text(face = "bold"))

ggsave("results/Fig_DEG_Barplot.pdf", plot = p_bar, width = 7.0, height = 3.6)

==============================================================================
  4. Heatmap of Apical-Basal Polarity
==============================================================================
expr_heat <- tpm_mat if ("PVRL1" %in% rownames(expr_heat) && !("NECTIN1" %in% rownames(expr_heat))) { rownames(expr_heat)[rownames(expr_heat) == "PVRL1"] <- "NECTIN1" } if ("PVRL3" %in% rownames(expr_heat) && !("NECTIN3" %in% rownames(expr_heat))) { rownames(expr_heat)[rownames(expr_heat) == "PVRL3"] <- "NECTIN3" }

target_genes <- c( "SCRIB", "NECTIN1", "ITGA6", "ITGA5", "NECTIN3", "PARD3", "CDH1", "ITGB4", "SNAI2", "CRB3", "CTNNB1", "OCLN", "TJP1" ) valid_genes <- target_genes[target_genes %in% rownames(expr_heat)]

cols_60_ctrl <- sort(grep("^d60_Ctrl", colnames(expr_heat), value = TRUE)) cols_60_dox <- sort(grep("^d60_dox", colnames(expr_heat), value = TRUE)) cols_80_ctrl <- sort(grep("^d80_Ctrl", colnames(expr_heat), value = TRUE)) selected_cols <- c(cols_60_ctrl, cols_60_dox, cols_80_ctrl)

sub_mat <- log2(expr_heat[valid_genes, selected_cols, drop = FALSE] + 1) sub_mat <- sub_mat[apply(sub_mat, 1, var) > 0, , drop = FALSE]

annotation_col <- data.frame( Group = factor( c(rep("d60_Ctrl", length(cols_60_ctrl)), rep("d60_dox40", length(cols_60_dox)), rep("d80_Ctrl", length(cols_80_ctrl))), levels = c("d60_Ctrl", "d60_dox40", "d80_Ctrl") ), row.names = selected_cols )

ann_colors <- list( Group = c( "d60_Ctrl" = "#4DBBD5", "d60_dox40" = "#E64B35", "d80_Ctrl" = "#3C5488" ) )

col_gaps <- cumsum(c(length(cols_60_ctrl), length(cols_60_dox))) my_breaks <- seq(-1.6, 1.6, length.out = 101)

p_heat_viridis <- pheatmap( sub_mat, scale = "row", breaks = my_breaks, color = viridis(100), clustering_distance_rows = "correlation", clustering_method = "ward.D2", treeheight_row = 22, cluster_cols = FALSE, gaps_col = col_gaps, annotation_col = annotation_col, annotation_colors = ann_colors, annotation_names_col = FALSE, cellwidth = 18, cellheight = 20, border_color = "white", fontsize_row = 10.5, fontsize_col = 9.5, angle_col = 45, labels_row = as.expression(lapply(rownames(sub_mat), function(x) bquote(italic(.(x))))), main = "Cell Polarity & Adhesion Genes\n(Color scale: Row Z-score of log2[TPM + 1])" )

pdf("results/Fig4F_Heatmap_Polarity.pdf", width = 5.8, height = 5.6) print(p_heat_viridis) dev.off()

png("results/Fig4F_Heatmap_Polarity.png", width = 5.8, height = 5.6, units = "in", res = 300) print(p_heat_viridis) dev.off()

==============================================================================
  5. GO Biological Process Enrichment (d60 Upregulated Genes)
==============================================================================
ego_60 <- enrichGO( gene = deg_60$up, universe = deg_60$bg, OrgDb = org.Hs.eg.db, keyType = "SYMBOL", ont = "BP", pAdjustMethod = "BH", pvalueCutoff = 0.05, qvalueCutoff = 0.05, readable = TRUE )

#Simplify redundant GO terms and exclude non-target organism terms
ego_60_clean <- simplify(ego_60, cutoff = 0.7, by = "p.adjust", select_fun = min) %>% dplyr::filter(!grepl("symbiont|another organism", Description))

p_d60_final <- dotplot(ego_60_clean, showCategory = 10, font.size = 11) + ggtitle("GO Biological Process: Snai2 Induction at d40-d60") + scale_color_viridis_c(direction = -1, name = "FDR") + theme_bw(base_size = 12) + theme( plot.title = element_text(face = "bold", size = 12), panel.grid.minor = element_blank(), axis.text.y = element_text(color = "black") )

print(p_d60_final) ggsave("results/Fig_GO_d60_Final.pdf", plot = p_d60_final, width = 7.2, height = 4.8) ggsave("results/Fig_GO_d60_Final.png", plot = p_d60_final, width = 7.2, height = 4.8, dpi = 300)
