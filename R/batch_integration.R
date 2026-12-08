# Rscript R/batch_integration.R GSE132465

suppressPackageStartupMessages({
  library(Seurat)
  library(anndata)
  library(ggplot2)
  library(dplyr)
})

args    <- commandArgs(trailingOnly = TRUE)
dataset <- if (length(args) > 0) args[1] else "GSE132465"

input_dir  <- file.path("data", paste0(dataset, "_for_batch_correction"))
output_dir <- file.path("results", paste0(dataset, "_after_batch"))
plots_dir  <- file.path(output_dir, "plots")
dir.create(plots_dir, showWarnings = FALSE, recursive = TRUE)

counts <- ReadMtx(
  mtx      = file.path(input_dir, "matrix.mtx"),
  cells    = file.path(input_dir, "barcodes.tsv"),
  features = file.path(input_dir, "features.tsv"),
  feature.column = 1
)
meta <- read.csv(file.path(input_dir, "metadata_cells.csv"), row.names = 1)
seurat_obj <- CreateSeuratObject(counts = counts, meta.data = meta[colnames(counts), , drop = FALSE])
seurat_obj$Sample <- as.factor(seurat_obj$Sample)

plot_samples <- function(obj, suffix, color) {
  for (s in unique(obj$Sample)) {
    p <- DimPlot(obj, reduction = "umap",
                 cells.highlight = colnames(obj)[obj$Sample == s],
                 cols.highlight = color, cols = "grey80") +
      ggtitle(paste("Sample", s, paste0("(", suffix, ")"))) + NoLegend()
    ggsave(file.path(plots_dir, paste0(s, "_", suffix, "_integration.png")), p, width = 6, height = 5)
  }
}

cat("Plotting BEFORE integration...\n")
seurat_obj <- seurat_obj %>%
  FindVariableFeatures(nfeatures = 2000) %>%
  ScaleData() %>%
  RunPCA(npcs = 30, verbose = FALSE) %>%
  RunUMAP(dims = 1:30, verbose = FALSE)
plot_samples(seurat_obj, "before", "blue")

cat("Integrating...\n")
obj_list <- SplitObject(seurat_obj, split.by = "Sample")
rm(seurat_obj); gc()

obj_list <- lapply(obj_list, function(x) {
  x <- FindVariableFeatures(x, selection.method = "vst", nfeatures = 2000, verbose = FALSE)
  x <- ScaleData(x, features = VariableFeatures(x), verbose = FALSE)
  RunPCA(x, npcs = 30, verbose = FALSE)
})

features <- SelectIntegrationFeatures(object.list = obj_list)
anchors  <- FindIntegrationAnchors(object.list = obj_list, anchor.features = features,
                                   reduction = "rpca", dims = 1:20, k.filter = 70)
integrated <- IntegrateData(anchorset = anchors, dims = 1:20, k.weight = 50)
rm(obj_list, anchors); gc()

cat("Plotting AFTER integration...\n")
DefaultAssay(integrated) <- "integrated"
integrated <- integrated %>% ScaleData() %>% RunPCA(verbose = FALSE) %>% RunUMAP(dims = 1:20)
plot_samples(integrated, "after", "red")

DefaultAssay(integrated) <- "RNA"
adata <- AnnData(
  obs  = integrated@meta.data,
  var  = data.frame(gene_names = rownames(integrated[["RNA"]]), row.names = rownames(integrated[["RNA"]])),
  obsm = list(X_pca = Embeddings(integrated, "pca"), X_umap = Embeddings(integrated, "umap"))
)
adata$write_h5ad(file.path(output_dir, paste0(dataset, "_COORDS_ONLY.h5ad")))
cat("=== COMPLETED ===\n")
