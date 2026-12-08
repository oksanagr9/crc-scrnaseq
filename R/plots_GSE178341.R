suppressPackageStartupMessages({
  library(Seurat)
  library(ggplot2)
  library(patchwork)
  library(RColorBrewer)
  library(viridis)
  library(Matrix)
})

output_dir  <- file.path("results", "plots_GSE178341")
coords_path <- file.path("results", "GSE178341_after_batch", "integrated_coordinates.csv")
data_dir    <- file.path("data", "GSE178341_for_all_graphics")
dir.create(output_dir, showWarnings = FALSE, recursive = TRUE)

cat("Чтение данных из экспортированных файлов...\n")

matrix <- readMM(file.path(data_dir, "matrix.mtx"))
features <- read.csv(file.path(data_dir, "features.tsv"), header = FALSE, sep = "\t")$V1
barcodes <- read.csv(file.path(data_dir, "barcodes.tsv"), header = FALSE, sep = "\t")$V1

rownames(matrix) <- features
colnames(matrix) <- barcodes

cat("Размер матрицы:", dim(matrix), "\n")

metadata <- read.csv(file.path(data_dir, "metadata_cells.csv"), row.names = 1)
cat("Доступные колонки в metadata:", paste(colnames(metadata), collapse = ", "), "\n")

metadata$batch <- gsub(".*(v[23])$", "\\1", metadata$Sample)
cat("Batch информация добавлена (по химии)\n")

metadata$Sample_type <- ifelse(grepl("_N", metadata$Sample), "Normal", "Tumor")
cat("Sample_type информация добавлена\n")

seurat_obj <- CreateSeuratObject(counts = matrix, meta.data = metadata)

seurat_obj <- SetAssayData(seurat_obj, layer = "data", new.data = matrix)

if("CD44" %in% rownames(seurat_obj)) {
  cd44_expression <- GetAssayData(seurat_obj, assay = "RNA", layer = "data")["CD44", ]
  seurat_obj$CD44_expression <- cd44_expression
  cat("Колонка CD44_expression создана\n")
}

cat("Объект Seurat создан:\n")
cat("  Клеток:", ncol(seurat_obj), "\n")
cat("  Генов:", nrow(seurat_obj), "\n")

cat("\nПроверка наличия UMAP координат...\n")

if(file.exists(coords_path)) {
  coords <- read.csv(coords_path, row.names = 1)
  
  tsne_cols <- grep("tSNE", colnames(coords), value = TRUE)
  umap_cols <- grep("UMAP", colnames(coords), value = TRUE)
  
  if(length(umap_cols) >= 2) {
    umap_coords <- as.matrix(coords[, umap_cols[1:2]])
    colnames(umap_coords) <- c("UMAP_1", "UMAP_2")
    rownames(umap_coords) <- rownames(coords)
    
    seurat_obj[["umap"]] <- CreateDimReducObject(
      embeddings = umap_coords,
      key = "UMAP_",
      assay = "RNA"
    )
    cat("UMAP координаты загружены\n")
  }
  
  if(length(tsne_cols) >= 2) {
    tsne_coords <- as.matrix(coords[, tsne_cols[1:2]])
    colnames(tsne_coords) <- c("tSNE_1", "tSNE_2")
    rownames(tsne_coords) <- rownames(coords)
    
    seurat_obj[["tsne"]] <- CreateDimReducObject(
      embeddings = tsne_coords,
      key = "tSNE_",
      assay = "RNA"
    )
    cat("tSNE координаты загружены\n")
  }
}

fixed_colors_all <- c(
  # Основные 6 типов
  "Epithelial cells" = "#1E88E5",  # синий
  "T cells" = "#E53935",            # красный
  "B cells" = "#43A047",            # зеленый
  "Myeloids" = "#8E44AD",           # фиолетовый
  "Stromal cells" = "#FF9800",      # оранжевый
  "Mast cells" = "#FDD835",         # желтый
  
  # Дополнительные типы из singleR
  "Astrocyte" = "#00ACC1",
  "B_cell" = "#43A047",
  "BM" = "#7CB342",
  "BM & Prog." = "#9CCC65",
  "Chondrocytes" = "#D4E157",
  "CMP" = "#FFB74D",
  "DC" = "#FF8A65",
  "Embryonic_stem_cells" = "#A1887F",
  "Endothelial_cells" = "#90A4AE",
  "Epithelial_cells" = "#1E88E5",
  "Erythroblast" = "#F06292",
  "Fibroblasts" = "#BA68C8",
  "Gametocytes" = "#9575CD",
  "GMP" = "#7986CB",
  "Hepatocytes" = "#64B5F6",
  "HSC_CD34+" = "#4FC3F7",
  "HSC_-G-CSF" = "#29B6F6",
  "iPS_cells" = "#26C6DA",
  "Keratinocytes" = "#FF7043",
  "Macrophage" = "#EF5350",
  "MLP" = "#EC407A",
  "Monocyte" = "#AB47BC",
  "MSC" = "#7E57C2",
  "Myelocyte" = "#5C6BC0",
  "Neurons" = "#42A5F5",
  "Neutrophils" = "#29B6F6",
  "NK_cell" = "#26A69A",
  "Osteoblasts" = "#66BB6A",
  "Pre-B_cell_CD34-" = "#9CCC65",
  "Pro-B_cell_CD34+" = "#D4E157",
  "Pro-Myelocyte" = "#FFB300",
  "Smooth_muscle_cells" = "#F4511E",
  "T_cells" = "#E53935",
  "Tissue_stem_cells" = "#6D4C41",
  
  # Другие возможные типы
  "Other" = "#BDBDBD",
  "Unknown" = "#9E9E9E"
)

plot_umap_fixed <- function(seurat_obj, group_by, title) {
  
  categories <- unique(seurat_obj@meta.data[[group_by]])
  
  used_colors <- fixed_colors_all[intersect(names(fixed_colors_all), categories)]
  
  missing_categories <- setdiff(categories, names(used_colors))
  if(length(missing_categories) > 0) {
    missing_colors <- setNames(rep("#BDBDBD", length(missing_categories)), missing_categories)
    used_colors <- c(used_colors, missing_colors)
  }
  
  p <- DimPlot(seurat_obj, reduction = "umap", group.by = group_by, 
               cols = used_colors, raster = FALSE) +
    theme_minimal() +
    theme(
      plot.title = element_text(size = 16, face = "bold", hjust = 0.5),
      legend.text = element_text(size = 10),
      legend.title = element_text(size = 12, face = "bold"),
      axis.title = element_text(size = 12),
      axis.text = element_text(size = 10),
      plot.margin = margin(1, 1, 1, 1, "cm"),
      panel.grid = element_blank(),
      panel.background = element_rect(fill = "white", color = NA),
      plot.background = element_rect(fill = "white", color = NA)
    ) +
    labs(title = title, x = "UMAP1", y = "UMAP2")
  
  return(p)
}

plot_violin_fixed <- function(seurat_obj, features, group_by, title, filename, split_by = NULL) {
  
  categories <- unique(seurat_obj@meta.data[[group_by]])
  used_colors <- fixed_colors_all[intersect(names(fixed_colors_all), categories)]
  
  missing_categories <- setdiff(categories, names(used_colors))
  if(length(missing_categories) > 0) {
    missing_colors <- setNames(rep("#BDBDBD", length(missing_categories)), missing_categories)
    used_colors <- c(used_colors, missing_colors)
  }
  
  if(!is.null(split_by)) {
    p <- VlnPlot(seurat_obj, features = features, 
                 group.by = group_by, split.by = split_by,
                 pt.size = 0, cols = c("#E53935", "#1E88E5")) +
      theme_minimal() +
      theme(
        axis.text.x = element_text(angle = 45, hjust = 1, size = 11),
        plot.title = element_text(size = 14, face = "bold", hjust = 0.5),
        panel.grid = element_blank(),
        panel.background = element_rect(fill = "white", color = NA),
        legend.position = "top"
      ) +
      labs(title = title, y = "Expression Level")
  } else {
    p <- VlnPlot(seurat_obj, features = features, 
                 group.by = group_by, pt.size = 0,
                 cols = used_colors) +
      theme_minimal() +
      theme(
        axis.text.x = element_text(angle = 45, hjust = 1, size = 11),
        plot.title = element_text(size = 14, face = "bold", hjust = 0.5),
        panel.grid = element_blank(),
        panel.background = element_rect(fill = "white", color = NA)
      ) +
      labs(title = title, y = "Expression Level")
  }
  
  ggsave(filename, p, width = 12, height = 8, dpi = 300)
  cat("  Сохранен:", basename(filename), "\n")
}

if("batch" %in% colnames(seurat_obj@meta.data)) {
  cat("\nСоздание UMAP по batch ID...\n")
  p_batch <- plot_umap_fixed(seurat_obj, "batch", "UMAP by Batch ID (after batch correction)")
  ggsave(file.path(output_dir, "01_umap_batch.png"), 
         p_batch, width = 12, height = 10, dpi = 300)
}

author_col <- "Author_cell_type"

if(author_col %in% colnames(seurat_obj@meta.data)) {
  cat("\nСоздание UMAP по основным типам клеток (авторская аннотация:", author_col, ")...\n")
  
  cell_types <- table(seurat_obj@meta.data[[author_col]])
  major_types <- names(sort(cell_types, decreasing = TRUE)[1:6])
  
  seurat_obj$major_cell_type <- ifelse(
    seurat_obj@meta.data[[author_col]] %in% major_types,
    as.character(seurat_obj@meta.data[[author_col]]),
    "Other"
  )
  seurat_obj$major_cell_type <- factor(seurat_obj$major_cell_type, 
                                       levels = c(major_types, "Other"))
  
  p_major <- plot_umap_fixed(seurat_obj, "major_cell_type", 
                             "UMAP by Major Cell Types (Author Annotation)")
  ggsave(file.path(output_dir, "02_umap_major_cell_types.png"), 
         p_major, width = 12, height = 10, dpi = 300)
  
  if("CD44_expression" %in% colnames(seurat_obj@meta.data)) {
    plot_violin_fixed(seurat_obj, "CD44_expression", "major_cell_type", 
                      "CD44 Expression by Cell Type (All samples)",
                      file.path(output_dir, "05a_CD44_violin_all.png"))
    
    plot_violin_fixed(seurat_obj, "CD44_expression", "major_cell_type",
                      "CD44 Expression by Cell Type (Normal vs Tumor)",
                      file.path(output_dir, "05b_CD44_violin_split.png"),
                      split_by = "Sample_type")
  }
}

annotations <- c("Consensus_cell_type", "Cell_type_celltypist", "Cell_type_singler_all", 
                 'Cell_type_singler_6_types', 'Cell_type_singler_6_types_with_mast')

for(ann in annotations) {
  if(ann %in% colnames(seurat_obj@meta.data)) {
    cat("\nСоздание UMAP по", ann, "...\n")
    
    p <- plot_umap_fixed(seurat_obj, ann, paste("UMAP by", ann))
    ggsave(file.path(output_dir, paste0("03_umap_", gsub(" ", "_", ann), ".png")), 
           p, width = 14, height = 10, dpi = 300)
    
    dist_table <- as.data.frame(table(seurat_obj@meta.data[[ann]]))
    colnames(dist_table) <- c(ann, "Count")
    write.csv(dist_table, 
              file.path(output_dir, paste0("distribution_", gsub(" ", "_", ann), ".csv")), 
              row.names = FALSE)
  }
}

if("CD44_expression" %in% colnames(seurat_obj@meta.data)) {
  cat("\nСоздание UMAP с окрашиванием по CD44 экспрессии...\n")
  
  p_cd44 <- FeaturePlot(seurat_obj, features = "CD44_expression", reduction = "umap", 
                        cols = c("lightgrey", "yellow", "red")) +
    theme_minimal() +
    theme(
      plot.title = element_text(size = 16, face = "bold", hjust = 0.5),
      legend.text = element_text(size = 10),
      legend.title = element_text(size = 12, face = "bold"),
      axis.title = element_text(size = 12),
      axis.text = element_text(size = 10),
      panel.grid = element_blank(),
      panel.background = element_rect(fill = "white", color = NA),
      plot.background = element_rect(fill = "white", color = NA)
    ) +
    labs(title = "UMAP - CD44 Expression", 
         x = "UMAP1", y = "UMAP2", color = "Expression")
  
  ggsave(file.path(output_dir, "04_umap_CD44_expression.png"), 
         p_cd44, width = 12, height = 10, dpi = 300)
}

if("CD44_expression" %in% colnames(seurat_obj@meta.data) && "major_cell_type" %in% colnames(seurat_obj@meta.data)) {
  
  cat("\nСоздание violin plots для CD44 отдельно по Normal и Tumor...\n")
  
  seurat_normal <- subset(seurat_obj, subset = Sample_type == "Normal")
  if(ncol(seurat_normal) > 0) {
    plot_violin_fixed(seurat_normal, "CD44_expression", "major_cell_type", 
                      "CD44 Expression by Cell Type (Normal samples)",
                      file.path(output_dir, "05c_CD44_violin_normal.png"))
  }
  
  seurat_tumor <- subset(seurat_obj, subset = Sample_type == "Tumor")
  if(ncol(seurat_tumor) > 0) {
    plot_violin_fixed(seurat_tumor, "CD44_expression", "major_cell_type", 
                      "CD44 Expression by Cell Type (Tumor samples)",
                      file.path(output_dir, "05d_CD44_violin_tumor.png"))
  }
  
  sample_stats <- as.data.frame(table(seurat_obj$Sample_type, seurat_obj$major_cell_type))
  colnames(sample_stats) <- c("Sample_Type", "Cell_Type", "Count")
  write.csv(sample_stats, file.path(output_dir, "sample_celltype_distribution.csv"), row.names = FALSE)
}

saveRDS(seurat_obj, file.path(output_dir, "seurat_obj_with_umap.rds"))

cat("\nВсе графики сохранены в папке:", output_dir, "\n")
