# Left- vs right-sided colorectal cancer: scRNA-seq reanalysis with a focus on CD44 signalling

Reanalysis of three public single-cell RNA-seq datasets of colorectal cancer (tumour and matched normal mucosa) to compare the cellular composition and CD44-mediated cell–cell communication between left- and right-sided tumours.

| Dataset | Cohort | Platform |
|---|---|---|
| [GSE132465](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE132465) | SMC (Lee et al., 2020) | 10x Genomics |
| [GSE144735](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE144735) | KUL3 (Lee et al., 2020) | 10x Genomics |
| [GSE178341](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE178341) | Pelka et al., 2021 | 10x Genomics (v2/v3) |

## Pipeline

1. **QC and preprocessing** (`notebooks/01–03`): QC, doublet removal (Scrublet), filtering.
2. **Batch correction** (`R/batch_integration.R`): Seurat RPCA integration by sample.
3. **Cell type annotation**: CellTypist (`Human_Colorectal_Cancer` model) collapsed to 6 major types; cells left as Unknown take the SingleR label (`R/singler_annotation.R`, Human Primary Cell Atlas). The consensus is compared with the authors' annotation.
4. **Malignant vs normal epithelium**: CopyKAT per patient with matched normal epithelium as the diploid reference (`R/copykat.R`), followed by a random forest classifier trained on confident CopyKAT calls (notebooks).
5. **Epithelial trajectories**: Monocle 2 (DDRTree) with bootstrap over 48 subsamples of 10,000 cells (`R/monocle_bootstrap.R`).
6. **CMS classification** (GSE144735, `notebooks/02`): CMSclassifier on pseudobulk and on single cells. The bulk classifiers transferred poorly to single-cell data.
7. **Cell composition, left vs right** (`notebooks/04`).
8. **Cell–cell communication**: CellChat, with HA (HAS1–3, HAPLN1) → CD44 interactions added to CellChatDB.
   - by side and condition: `notebooks/05_cellchat_by_side.ipynb`;
   - per patient (tumour samples, all three datasets) with a patient-level left-vs-right test (Mann–Whitney U, BH correction, rank-biserial effect size): `R/cellchat_per_patient.R`.
9. **Figures**: `R/plots_GSE178341.R`.

## Structure

```
notebooks/
  01_GSE132465.ipynb
  02_GSE144735.ipynb
  03_GSE178341.ipynb
  04_cell_composition_left_vs_right.ipynb
  05_cellchat_by_side.ipynb
R/
  batch_integration.R      Rscript R/batch_integration.R <GSE_ID>
  singler_annotation.R     Rscript R/singler_annotation.R <GSE_ID>
  copykat.R                Rscript R/copykat.R <epithelium.h5ad> <out_dir>
  monocle_bootstrap.R
  cellchat_per_patient.R
  plots_GSE178341.R
```

Paths are relative to the repository root. Raw GEO files go to `data/`; the notebooks write intermediate exports (matrix.mtx, barcodes.tsv, features.tsv, metadata_cells.csv) to `data/<GSE_ID>_for_*`; scripts write to `results/`. Neither folder is tracked.

The notebooks are working analysis notebooks. Cells were run interactively and in a different order, so the notebooks are not meant to be executed top to bottom.

## Main tools

Python: scanpy, Scrublet, CellTypist, scikit-learn. R: Seurat, SingleR/celldex, CopyKAT, Monocle 2, CellChat, CMSclassifier.
