# Monocle 2 (DDRTree) на эпителии GSE178341 с бутстрепом:
# n_batches подвыборок по batch_size клеток, псевдовремя агрегируется по клетке.
# Вход: log-нормализованная экспрессия (uninormal), эпителий = пересечение авторской и консенсусной аннотаций.

suppressPackageStartupMessages({
  library(monocle)
  library(Matrix)
  library(ggplot2)
  library(Seurat)
  library(dplyr)
  library(doParallel)
  library(foreach)
})

data_dir   <- file.path("data", "GSE178341_for_monocle")
output_dir <- file.path("results", "monocle")
batch_size <- 10000
n_batches  <- 48
n_cores    <- 2
n_plot     <- 3
dir.create(output_dir, showWarnings = FALSE, recursive = TRUE)

cat("Reading data...\n")
expr <- as(readMM(file.path(data_dir, "matrix.mtx")), "CsparseMatrix")
cells_meta <- read.csv(file.path(data_dir, "metadata_cells.csv"), stringsAsFactors = FALSE)
genes_meta <- read.csv(file.path(data_dir, "metadata_genes.csv"), stringsAsFactors = FALSE)
colnames(expr) <- cells_meta[, 1]
rownames(expr) <- make.unique(genes_meta[, 1])
rownames(cells_meta) <- cells_meta[, 1]
cells_meta <- cells_meta[, -1, drop = FALSE]

epi_cells <- rownames(cells_meta)[cells_meta$Author_cell_type == "Epithelial cells" &
                                  cells_meta$Consensus_cell_type == "Epithelial cells"]
cat("Epithelial cells:", length(epi_cells), "\n")

expr_epi <- expr[, epi_cells]
meta_epi <- cells_meta[epi_cells, ]
rm(expr, cells_meta, genes_meta); gc()

cat("Finding HVG...\n")
seurat_epi <- CreateSeuratObject(counts = expr_epi)
seurat_epi <- FindVariableFeatures(seurat_epi, selection.method = "vst", nfeatures = 2000, verbose = FALSE)
ordering_genes <- VariableFeatures(seurat_epi)
rm(seurat_epi); gc()

build_cds <- function(cells) {
  mat <- expr_epi[, cells]
  fd  <- new("AnnotatedDataFrame", data = data.frame(gene_short_name = rownames(mat), row.names = rownames(mat)))
  pd  <- new("AnnotatedDataFrame", data = meta_epi[cells, ])
  cds <- newCellDataSet(mat, phenoData = pd, featureData = fd, expressionFamily = uninormal())
  cds <- setOrderingFilter(cds, ordering_genes)
  cds <- reduceDimension(cds, max_components = 2, reduction_method = "DDRTree",
                         norm_method = "none", pseudo_expr = 0, verbose = FALSE)
  orderCells(cds)
}

set.seed(12345)
batch_cells <- lapply(seq_len(n_batches), function(i) sample(epi_cells, batch_size))

cl <- makeCluster(n_cores)
registerDoParallel(cl)
cat("Running", n_batches, "batches...\n")

results <- foreach(i = seq_len(n_batches), .packages = c("monocle", "Matrix"),
                   .export = c("build_cds", "expr_epi", "meta_epi", "ordering_genes")) %dopar% {
  tryCatch({
    cds <- build_cds(batch_cells[[i]])
    data.frame(barcode             = rownames(pData(cds)),
               pseudotime          = pData(cds)$Pseudotime,
               state               = pData(cds)$State,
               batch               = i,
               cell_type_author    = pData(cds)$Cell_type,
               cell_type_consensus = pData(cds)$Consensus_cell_type)
  }, error = function(e) NULL)
}
stopCluster(cl)

all_batches <- bind_rows(results)
cat("Successful batches:", length(unique(all_batches$batch)), "of", n_batches, "\n")

aggregated <- all_batches %>%
  group_by(barcode, cell_type_author, cell_type_consensus) %>%
  summarise(pseudotime_median = median(pseudotime, na.rm = TRUE),
            pseudotime_mean   = mean(pseudotime, na.rm = TRUE),
            pseudotime_sd     = sd(pseudotime, na.rm = TRUE),
            n_batches         = n(),
            .groups = "drop")

write.csv(aggregated, file.path(output_dir, "trajectory_bootstrap_aggregated_GSE178341.csv"), row.names = FALSE)

cat("Plotting", n_plot, "batches...\n")
pdf(file.path(output_dir, "trajectory_plots_epi_GSE178341.pdf"), width = 10, height = 8)
for (i in seq_len(n_plot)) {
  cds <- build_cds(batch_cells[[i]])
  print(plot_cell_trajectory(cds, color_by = "Cell_type") + ggtitle(paste("Author annotation - batch", i)))
  print(plot_cell_trajectory(cds, color_by = "Consensus_cell_type") + ggtitle(paste("Consensus annotation - batch", i)))
  rm(cds); gc()
}
dev.off()

cat("Unique cells with pseudotime:", nrow(aggregated), "\n")
