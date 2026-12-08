# Rscript R/singler_annotation.R GSE178341
# Вход: log1p(CPM), без батч-коррекции

suppressPackageStartupMessages({
  library(Seurat)
  library(SingleR)
  library(celldex)
  library(ggplot2)
  library(patchwork)
  library(Matrix)
})

args    <- commandArgs(trailingOnly = TRUE)
dataset <- if (length(args) > 0) args[1] else "GSE178341"

input_dir  <- file.path("data", paste0(dataset, "_for_batch_correction"))
output_dir <- file.path("results", "singler")
dir.create(output_dir, showWarnings = FALSE, recursive = TRUE)

cat("Загрузка данных...\n")
counts <- ReadMtx(
  mtx      = file.path(input_dir, "matrix.mtx"),
  cells    = file.path(input_dir, "barcodes.tsv"),
  features = file.path(input_dir, "features.tsv"),
  feature.column = 1
)
meta <- read.csv(file.path(input_dir, "metadata_cells.csv"), row.names = 1)

common_cells <- intersect(colnames(counts), rownames(meta))
all_data <- CreateSeuratObject(counts = counts[, common_cells], meta.data = meta[common_cells, , drop = FALSE])
LayerData(all_data, assay = "RNA", layer = "data") <- LayerData(all_data, assay = "RNA", layer = "counts")
rm(counts); gc()

cat("Аннотация SingleR...\n")
hpca <- HumanPrimaryCellAtlasData()
expr <- LayerData(all_data, assay = "RNA", layer = "data")
all_data$SingleR_label <- SingleR(test = expr, ref = hpca, labels = hpca$label.main)$labels

cell_type_map <- list(
  "Epithelial cells" = c("Epithelial_cells", "Tissue_stem_cells", "Hepatocytes", "Keratinocytes",
                         "iPS_cells", "Embryonic_stem_cells"),
  "Stromal cells"    = c("Endothelial_cells", "Fibroblasts", "Smooth_muscle_cells", "Chondrocytes",
                         "MSC", "Osteoblasts", "Astrocyte", "Neurons"),
  "Myeloids"         = c("Monocyte", "Macrophage", "DC", "Neutrophils", "CMP", "GMP", "Pro-Myelocyte",
                         "BM & Prog.", "BM", "HSC_CD34+", "HSC_-G-CSF", "MEP"),
  "T cells"          = c("T_cells", "NK_cell"),
  "B cells"          = c("B_cell", "Pre-B_cell_CD34-", "Pro-B_cell_CD34+")
)
label_to_type <- setNames(rep(names(cell_type_map), lengths(cell_type_map)), unlist(cell_type_map))
all_data$CellType6 <- unname(label_to_type[all_data$SingleR_label])
all_data$CellType6[is.na(all_data$CellType6)] <- "Unknown"

cat("Тучные клетки...\n")
mast_markers <- intersect(c("CPA3", "TPSAB1", "TPSB2", "MS4A2", "FCER1A", "KIT", "HDC", "TPSD1", "CMA1"),
                          rownames(all_data))
mast_score <- scale(colMeans(as.matrix(expr[mast_markers, , drop = FALSE])))[, 1]
all_data$Mast_Score <- mast_score
all_data$CellType6_with_Mast <- all_data$CellType6
all_data$CellType6_with_Mast[mast_score > quantile(mast_score, 0.99)] <- "Mast cells"

cat("Визуализация...\n")
all_data <- FindVariableFeatures(all_data, selection.method = "vst", nfeatures = 2000)
all_data <- ScaleData(all_data)
all_data <- RunPCA(all_data, npcs = 30, verbose = FALSE)
all_data <- RunTSNE(all_data, dims = 1:20)

celltype_colors <- c("Epithelial cells" = "#1f77b4", "T cells" = "#ff7f0e", "B cells" = "#2ca02c",
                     "Mast cells" = "#d62728", "Myeloids" = "#9467bd", "Stromal cells" = "#8c564b",
                     "Unknown" = "#7f7f7f")
p1 <- DimPlot(all_data, reduction = "tsne", group.by = "CellType6", label = TRUE, repel = TRUE) + NoLegend()
p2 <- DimPlot(all_data, reduction = "tsne", group.by = "CellType6_with_Mast", cols = celltype_colors)
ggsave(file.path(output_dir, paste0("singleR_", dataset, ".png")), p1 + p2, width = 14, height = 6)

write.csv(all_data@meta.data, file.path(output_dir, paste0("metadata_singler_annotation_", dataset, ".csv")))
saveRDS(all_data, file.path(output_dir, paste0("seurat_singler_", dataset, ".rds")))
