# Read only the RNA rows from the joint ARC feature-barcode matrix.
read_arc_rna_h5 <- function(path, gene_symbols = FALSE) {
    sce <- DropletUtils::read10xCounts(path, type = "HDF5", version = "3")
    genes <- SummarizedExperiment::rowData(sce)$Type == "Gene Expression"
    if (!any(genes)) stop("Missing Gene Expression features: ", path)
    rna <- sce[genes, ]
    features <- as.data.frame(SummarizedExperiment::rowData(rna)[, c("ID", "Symbol", "Type")])
    barcodes <- as.character(SummarizedExperiment::colData(rna)$Barcode)
    counts <- methods::as(SummarizedExperiment::assay(rna, "counts"), "dgCMatrix")
    rownames(counts) <- if (gene_symbols) make.unique(as.character(features$Symbol)) else as.character(features$ID)
    colnames(counts) <- barcodes
    list(counts = counts, features = features, barcodes = barcodes)
}
