# Rscript R/copykat.R data/adata_raw_filt_for_copykat_GSE132465.h5ad results/copykat_GSE132465
# Для каждого пациента с парой норма/опухоль нормальный эпителий используется как диплоидный референс

suppressPackageStartupMessages({
  library(Seurat)
  library(copykat)
  library(Matrix)
  library(zellkonverter)
})

Sys.setenv(OMP_NUM_THREADS = "1", MKL_NUM_THREADS = "1", OPENBLAS_NUM_THREADS = "1")

args      <- commandArgs(trailingOnly = TRUE)
h5ad_path <- args[1]
out_dir   <- args[2]
n_cores   <- 10
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)

message("Читаю .h5ad ...")
sce <- zellkonverter::readH5AD(h5ad_path)
assay_name <- if ("counts" %in% SummarizedExperiment::assayNames(sce)) "counts" else "X"
counts <- as(SummarizedExperiment::assay(sce, assay_name), "dgCMatrix")

meta <- as.data.frame(SummarizedExperiment::colData(sce))
rownames(meta) <- colnames(sce)
if (!"Sample" %in% colnames(meta)) stop("Нет колонки Sample")

meta$Patient_ID  <- gsub("^([^_-]+)[_-].*$", "\\1", meta$Sample)
meta$Sample_type <- ifelse(grepl("N$", meta$Sample), "Normal",
                    ifelse(grepl("T$", meta$Sample), "Tumor", "Unknown"))
meta <- meta[meta$Sample_type != "Unknown", ]

paired_patients <- intersect(unique(meta$Patient_ID[meta$Sample_type == "Normal"]),
                             unique(meta$Patient_ID[meta$Sample_type == "Tumor"]))
message(sprintf("Пациентов с парой норма-рак: %d", length(paired_patients)))

id_type <- if (any(grepl("^ENSG\\d", rownames(counts)))) "E" else "S"
patient_results <- list()

for (patient_id in paired_patients) {
  normal_cells <- rownames(meta)[meta$Patient_ID == patient_id & meta$Sample_type == "Normal"]
  tumor_cells  <- rownames(meta)[meta$Patient_ID == patient_id & meta$Sample_type == "Tumor"]
  if (length(normal_cells) < 50 || length(tumor_cells) < 30) next

  message(sprintf("%s (N=%d, T=%d)", patient_id, length(normal_cells), length(tumor_cells)))

  pdf(NULL)
  ck <- copykat(
    rawmat = counts[, c(normal_cells, tumor_cells), drop = FALSE],
    id.type = id_type,
    genome = "hg20",
    norm.cell.names = normal_cells,
    ngene.chr = 5,
    win.size = 25,
    KS.cut = 0.05,
    distance = "euclidean",
    plot.genes = TRUE,
    output.seg = FALSE,
    n.cores = n_cores
  )
  dev.off()

  pred <- as.data.frame(ck$prediction)
  write.table(pred, file.path(out_dir, sprintf("copykat_pred_%s.tsv", patient_id)),
              sep = "\t", quote = FALSE, row.names = FALSE)

  calls <- pred$copykat.pred[pred$cell.names %in% tumor_cells]
  n_aneuploid <- sum(calls == "aneuploid")
  patient_results[[patient_id]] <- data.frame(
    patient       = patient_id,
    n_normal_ref  = length(normal_cells),
    n_tumor       = length(tumor_cells),
    n_aneuploid   = n_aneuploid,
    n_diploid     = sum(calls == "diploid"),
    pct_aneuploid = round(n_aneuploid / length(tumor_cells) * 100, 2)
  )

  rm(ck, pred); gc()
}

all_results <- do.call(rbind, patient_results)
rownames(all_results) <- NULL
all_results <- all_results[order(all_results$pct_aneuploid, decreasing = TRUE), ]
write.csv(all_results, file.path(out_dir, "copykat_paired_summary.csv"), row.names = FALSE)
message(sprintf("Готово. Результаты в: %s", out_dir))
