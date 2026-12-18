# 00_gates.R — Deterministic entry gate for TBI-HippoAtlas (GSE333879)
suppressPackageStartupMessages({
  library(Seurat)
})

.SEURAT_DIR <- Sys.getenv("TBI_HIPPOATLAS_SEURAT_DIR", unset = normalizePath(file.path("..", "data"), mustWork = FALSE))

.DEFINITIVE_RDS <- list(
  atlas = "novogene_atlas_annotated.rds"
)

.EXPECTED <- list(
  atlas_total = 35047,
  n_groups    = 3,
  group_names = c("Sham", "CCI_Scr", "CCI_TGFbetaR1_KO"),
  n_celltypes = 7
)

load_definitive_rds <- function(key = "atlas", group_col = NULL) {
  if (!key %in% names(.DEFINITIVE_RDS))
    stop(sprintf("Unsupported RDS key: '%s'. Allowed: %s", key, paste(names(.DEFINITIVE_RDS), collapse = ", ")))
  fpath <- file.path(.SEURAT_DIR, .DEFINITIVE_RDS[[key]])
  if (!file.exists(fpath))
    stop(sprintf("RDS file not found: %s (set TBI_HIPPOATLAS_SEURAT_DIR)", fpath))

  message(sprintf("[gate] Loading %s ...", .DEFINITIVE_RDS[[key]]))
  seu <- readRDS(fpath)

  n <- ncol(seu)
  if (key == "atlas" && n != .EXPECTED$atlas_total)
    stop(sprintf("CELLNUM FAIL: %d != %d", n, .EXPECTED$atlas_total))

  if (is.null(group_col)) {
    cand <- intersect(c("group", "Group", "orig.ident", "condition", "sample", "library"), colnames(seu@meta.data))
    group_col <- if (length(cand)) cand[1] else NA
  }
  if (!is.na(group_col)) {
    grps <- unique(as.character(seu@meta.data[[group_col]]))
    if (length(grps) != .EXPECTED$n_groups)
      stop(sprintf("GROUP FAIL: %d != %d", length(grps), .EXPECTED$n_groups))
  }

  ann_cand <- intersect(c("novogene_celltype", "cell_type", "celltype", "CellType", "annotation"), colnames(seu@meta.data))
  if (!length(ann_cand)) stop("ANNOTATION FAIL: missing cell-type column")
  if (length(unique(seu@meta.data[[ann_cand[1]]])) != .EXPECTED$n_celltypes)
    stop("ANNOTATION FAIL: expected 7 curated hippocampal cell classes")

  message("[gate] All entry checks passed (35,047 nuclei, 3 libraries, 7 cell classes).")
  seu
}
