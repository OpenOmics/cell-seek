# Cell Ranger ARC uses the unified barcode in its matrix, fragments and metrics.
read_arc_atac <- function(matrix_path, metrics_path) {
  assays <- Seurat::Read10X_h5(matrix_path)
  if (!"Peaks" %in% names(assays)) stop("ARC matrix is missing Peaks features: ", matrix_path)
  peaks <- assays[["Peaks"]]
  rm(assays)
  columns <- c("barcode", "atac_fragments", "atac_peak_region_fragments")
  metrics <- data.table::fread(metrics_path, select = columns, data.table = FALSE, nThread = 1)
  if (!all(columns %in% names(metrics))) stop("Incomplete ARC ATAC metrics: ", metrics_path)
  index <- match(colnames(peaks), metrics$barcode)
  if (anyNA(index)) stop("Missing ARC metrics for filtered peak barcodes: ", metrics_path)
  metrics <- metrics[index, , drop = FALSE]
  rownames(metrics) <- metrics$barcode
  metrics$passed_filters <- metrics$atac_fragments
  metrics$peak_region_fragments <- metrics$atac_peak_region_fragments
  list(counts = peaks, metrics = metrics)
}
