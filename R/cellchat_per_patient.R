# CellChat отдельно для опухолевого образца каждого пациента (GSE144735, GSE178341, GSE132465),
# извлечение CD44-взаимодействий и сравнение левой и правой стороны на уровне пациентов (Mann–Whitney + BH).

suppressPackageStartupMessages({
  library(Seurat)
  library(CellChat)
  library(dplyr)
  library(Matrix)
})

cat("Время:", format(Sys.time(), "%Y-%m-%d %H:%M:%S"), "\n")

data_dir_144 <- file.path("data", "GSE144735_for_batch_correction")
data_dir_17  <- file.path("data", "GSE178341_for_cellchat")
data_dir_13  <- file.path("data", "GSE132465_for_cellchat")
side_info_17 <- file.path("data", "GSE178341_crc10x_full_c295v4_submit_metatables.csv.gz")
output_dir   <- file.path("results", "cellchat_per_patient")

MIN_CELLS_PER_PATIENT <- 80
MIN_CELLS_PER_CLUSTER <- 10
MIN_CELL_TYPES        <- 3
THRESH_PC             <- 0.1

dir.create(output_dir, showWarnings = FALSE, recursive = TRUE)

# ---------------- CellChatDB + HA -> CD44 ----------------
CellChatDB <- CellChatDB.human
custom_interactions <- data.frame(
  interaction_name = c("HAS1_CD44", "HAS2_CD44", "HAS3_CD44", "HA_rich_ECM_(HAPLN1+)_CD44"),
  pathway_name     = "HA_Pathway",
  ligand           = c("HAS1", "HAS2", "HAS3", "HAPLN1"),
  receptor         = "CD44",
  annotation       = "Secreted Signaling",
  evidence         = "Literature",
  stringsAsFactors = FALSE
)
for (col in setdiff(colnames(CellChatDB$interaction), colnames(custom_interactions))) {
  custom_interactions[[col]] <- NA
}
CellChatDB$interaction <- rbind(CellChatDB$interaction,
                                custom_interactions[, colnames(CellChatDB$interaction)])
cat("Взаимодействий в БД:", nrow(CellChatDB$interaction), "\n")

# ---------------- функции ----------------
load_mtx <- function(dir) {
  m <- readMM(file.path(dir, "matrix.mtx"))
  rownames(m) <- read.table(file.path(dir, "features.tsv"), header = FALSE)$V1
  colnames(m) <- read.table(file.path(dir, "barcodes.tsv"), header = FALSE)$V1
  as(m, "CsparseMatrix")
}

process_cellchat <- function(obj, label) {
  obj@DB <- CellChatDB
  obj <- subsetData(obj)
  obj <- identifyOverExpressedGenes(obj, thresh.pc = THRESH_PC)
  if (length(obj@var.features) == 0) {
    message("  [SKIP] ", label, ": нет overexpressed генов")
    return(NULL)
  }
  obj <- identifyOverExpressedInteractions(obj)
  if (is.null(obj@LR$LRsig) || nrow(obj@LR$LRsig) == 0) {
    message("  [SKIP] ", label, ": нет значимых LR-пар")
    return(NULL)
  }
  tryCatch({
    obj <- computeCommunProb(obj, type = "truncatedMean", trim = 0.1)
    obj <- filterCommunication(obj, min.cells = MIN_CELLS_PER_CLUSTER)
    obj <- computeCommunProbPathway(obj)
    aggregateNet(obj)
  }, error = function(e) {
    message("  [ERROR] ", label, ": ", e$message)
    NULL
  })
}

extract_cd44 <- function(obj) {
  df <- tryCatch(subsetCommunication(obj), error = function(e) NULL)
  if (is.null(df) || nrow(df) == 0) return(NULL)
  df <- unique(df[grepl("CD44", paste(df$ligand, df$receptor, df$interaction_name), ignore.case = TRUE), ])
  if (nrow(df) == 0) NULL else df
}

run_dataset <- function(obj, group_col, dataset) {
  cat("\n=== CellChat по пациентам", dataset, "(Tumor) ===\n")
  counts <- GetAssayData(obj, assay = "RNA", layer = "counts")
  md     <- obj@meta.data
  tumor  <- md$Sample_type == "Tumor" & !is.na(md$Patient_ID)
  res    <- list()

  for (pid in unique(md$Patient_ID[tumor])) {
    sel   <- tumor & md$Patient_ID == pid
    cells <- rownames(md)[sel]
    side  <- na.omit(unique(md$Side[sel]))[1]
    cat("\n--- Пациент:", pid, "| Side:", side, "| Клеток:", length(cells), "---\n")

    if (length(cells) < MIN_CELLS_PER_PATIENT) {
      cat("  [SKIP] мало клеток\n")
      next
    }
    if (sum(table(md[cells, group_col]) >= MIN_CELLS_PER_CLUSTER) < MIN_CELL_TYPES) {
      cat("  [SKIP] мало типов клеток с >=", MIN_CELLS_PER_CLUSTER, "клетками\n")
      next
    }

    chat <- tryCatch(createCellChat(object = counts[, cells], meta = md[cells, ], group.by = group_col),
                     error = function(e) { message("  [ERROR] createCellChat: ", e$message); NULL })
    if (!is.null(chat)) chat <- process_cellchat(chat, pid)
    if (is.null(chat)) next

    ints <- extract_cd44(chat)
    if (!is.null(ints)) {
      ints$Patient_ID  <- pid
      ints$Side        <- side
      ints$Sample_type <- "Tumor"
      ints$Dataset     <- dataset
      res[[pid]] <- ints
      cat("  [OK] CD44-взаимодействий:", nrow(ints), "\n")
    }
    rm(chat); gc()
  }

  if (length(res) == 0) stop("Нет данных ни для одного пациента ", dataset)
  out <- bind_rows(res)
  cat("\n", dataset, ": строк", nrow(out), "| пациентов", length(unique(out$Patient_ID)), "\n")
  write.csv(out, file.path(output_dir, paste0("CD44_interactions_per_patient_", dataset, ".csv")), row.names = FALSE)
  out
}

# ---------------- GSE144735 ----------------
side_map_144 <- c(KUL01 = "right", KUL19 = "left", KUL21 = "left",
                  KUL28 = "left", KUL30 = "right", KUL31 = "left")

counts_144 <- load_mtx(data_dir_144)
meta_144   <- read.csv(file.path(data_dir_144, "metadata_cells.csv"), row.names = 1)
cells_144  <- intersect(colnames(counts_144), rownames(meta_144))
cells_144  <- cells_144[!grepl("-B$", meta_144[cells_144, "Sample"])]

obj_144 <- CreateSeuratObject(counts = counts_144[, cells_144], meta.data = meta_144[cells_144, ])
obj_144$Patient_ID  <- gsub("-[TN]$", "", obj_144$Sample)
obj_144$Side        <- unname(side_map_144[obj_144$Patient_ID])
obj_144$Sample_type <- ifelse(grepl("-N$", obj_144$Sample), "Normal", "Tumor")
obj_144 <- subset(obj_144, subset = Cell_type != "Unknown" & !is.na(Side))
rm(counts_144, meta_144); gc()

# ---------------- GSE178341 ----------------
counts_17 <- load_mtx(data_dir_17)
meta_17   <- read.csv(file.path(data_dir_17, "metadata_cells.csv"), row.names = 1)
side_info <- read.csv(gzfile(side_info_17), row.names = 1)

obj_17 <- CreateSeuratObject(counts = counts_17, meta.data = meta_17)
obj_17$Side        <- side_info[colnames(obj_17), "TissueSiteSimple"]
obj_17$Sample_type <- ifelse(grepl("_N", obj_17$Sample), "Normal", "Tumor")
obj_17$Patient_ID  <- gsub("^([A-Z0-9]+_[TN])_.*$", "\\1", obj_17$Sample)
obj_17 <- subset(obj_17, subset = Consensus_cell_type != "Unknown")
rm(counts_17, meta_17, side_info); gc()

# ---------------- GSE132465 ----------------
counts_13 <- load_mtx(data_dir_13)
meta_13   <- read.csv(file.path(data_dir_13, "metadata_cells.csv"), row.names = 1)

obj_13 <- CreateSeuratObject(counts = counts_13, meta.data = meta_13)
obj_13$Side <- meta_13[colnames(obj_13), "TissueSiteSimple"]
if (!"Sample_type" %in% colnames(obj_13@meta.data)) {
  obj_13$Sample_type <- ifelse(grepl("N", obj_13$Sample), "Normal", "Tumor")
}
obj_13$Patient_ID <- gsub("^([A-Z0-9]+[TN]).*$", "\\1", obj_13$Sample)
obj_13 <- subset(obj_13, subset = Consensus_cell_type != "Unknown")
rm(counts_13, meta_13); gc()

# ---------------- CellChat ----------------
all_combined <- bind_rows(
  run_dataset(obj_144, "Cell_type",           "GSE144735"),
  run_dataset(obj_17,  "Consensus_cell_type", "GSE178341"),
  run_dataset(obj_13,  "Consensus_cell_type", "GSE132465")
)
all_combined$Side <- tolower(all_combined$Side)

cat("\nИтого строк:", nrow(all_combined), "| пациентов:", length(unique(all_combined$Patient_ID)), "\n")
print(table(all_combined$Side, all_combined$Dataset))
write.csv(all_combined, file.path(output_dir, "all_CD44_interactions_combined_long.csv"), row.names = FALSE)

# ---------------- статистика: left vs right ----------------
# Единица наблюдения — пациент; пациенты без взаимодействия получают prob = 0.
# effect_size_rb = 1 - 2U / (n_left * n_right): > 0 — выше справа, < 0 — выше слева.

all_pts <- unique(all_combined[, c("Patient_ID", "Side")])

run_test_pair <- function(df_sub, interaction_nm, src, tgt) {
  per_patient <- df_sub %>%
    group_by(Patient_ID) %>%
    summarise(prob = mean(prob, na.rm = TRUE), .groups = "drop")
  per_patient <- merge(all_pts, per_patient, by = "Patient_ID", all.x = TRUE)
  per_patient$prob[is.na(per_patient$prob)] <- 0

  left  <- per_patient$prob[per_patient$Side == "left"]
  right <- per_patient$prob[per_patient$Side == "right"]

  res <- data.frame(
    interaction_name = interaction_nm, source = src, target = tgt,
    n_left = length(left), n_right = length(right),
    nz_left = sum(left > 0), nz_right = sum(right > 0),
    median_left = median(left), median_right = median(right),
    mean_left = mean(left), mean_right = mean(right),
    pvalue_mw = NA_real_, effect_size_rb = NA_real_, note = "ok",
    stringsAsFactors = FALSE
  )
  if (length(left) < 3 || length(right) < 3) {
    res$note <- "too_few_patients"
    return(res)
  }
  mw <- wilcox.test(left, right, exact = FALSE)
  res$pvalue_mw      <- mw$p.value
  res$effect_size_rb <- unname(1 - 2 * mw$statistic / (length(left) * length(right)))
  res
}

test_keys <- distinct(all_combined, interaction_name, source, target)
cat("\nУникальных пар для теста:", nrow(test_keys), "\n")

test_results <- bind_rows(lapply(seq_len(nrow(test_keys)), function(i) {
  k <- test_keys[i, ]
  df_sub <- all_combined[all_combined$interaction_name == k$interaction_name &
                         all_combined$source == k$source &
                         all_combined$target == k$target, ]
  run_test_pair(df_sub, k$interaction_name, k$source, k$target)
}))

test_results$pvalue_fdr <- NA_real_
valid <- !is.na(test_results$pvalue_mw)
test_results$pvalue_fdr[valid] <- p.adjust(test_results$pvalue_mw[valid], method = "BH")
test_results <- test_results[order(test_results$pvalue_mw, na.last = TRUE), ]

write.csv(test_results, file.path(output_dir, "all_CD44_interactions_test_final.csv"), row.names = FALSE)
cat("\nВремя завершения:", format(Sys.time(), "%Y-%m-%d %H:%M:%S"), "\n")
