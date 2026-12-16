# Export only gene expression counts for CellBender with the original ARC barcodes.
args <- commandArgs(trailingOnly = TRUE)
sce <- DropletUtils::read10xCounts(args[1], type = "HDF5", version = "3")
genes <- SummarizedExperiment::rowData(sce)$Type == "Gene Expression"
if (!any(genes)) stop("Missing Gene Expression features: ", args[1])
rna <- sce[genes, ]
features <- SummarizedExperiment::rowData(rna)
counts <- methods::as(SummarizedExperiment::assay(rna, "counts"), "dgCMatrix")
DropletUtils::write10xCounts(
    args[2], counts, type = "HDF5", version = "3", overwrite = TRUE,
    gene.id = features$ID, gene.symbol = features$Symbol, gene.type = features$Type,
    genome = rhdf5::h5read(args[1], "matrix/features/genome")[genes],
    barcodes = as.character(SummarizedExperiment::colData(rna)$Barcode)
)
