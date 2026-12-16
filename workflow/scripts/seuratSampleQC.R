library(Seurat)
library(ggplot2)
library(gridExtra)
library(SingleR)
library(scRNAseq)
library(scater)
library(cluster)
library(optparse)
library(dplyr)
library(stringr)

option_list <- list(
  make_option(c("-w", "--workdir"), type='character', action='store', default=NA,
              help="Path to the working directory"),
  make_option(c("-d", "--datapath"), type='character', action='store', default=NA,
              help="Path to the 10X output filtered features directory"),
  make_option(c("-s", "--sample"), type='character', action='store', default="sample",
              help="Sample name to be stored within Seurat metadata"),
  make_option(c("-p", "--project"), type='character', action='store', default="project",
              help="Project name to be stored within Seurat metadata"),
  make_option(c("-f", "--filterfile"), type='character', action='store', default=NA,
              help="CSV file containing filters to be applied"),
  make_option(c("-m", "--metadata"), type='character', action='store', default=NA,
              help="Metadata file with information to add to samples"),
  make_option("--multiome", action="store_true", default=FALSE,
              help="Use RNA features and RNA QC columns from a multiome sample"),
  make_option("--matrix-source", type='character', default="cellranger",
              help="Source of input counts: cellranger, soupx, or cellbender")
)

opt <- parse_args(OptionParser(option_list=option_list))

if (opt$multiome && endsWith(opt$datapath, ".h5")) {
  source("workflow/scripts/arcRnaInputs.R")
  data <- read_arc_rna_h5(opt$datapath, gene_symbols = TRUE)$counts
} else {
  data <- Read10X(opt$datapath)
  if (opt$multiome && opt$`matrix-source` == "cellranger") {
    if (!"Gene Expression" %in% names(data)) stop("ARC matrix is missing Gene Expression features")
    data <- data[["Gene Expression"]]
  }
}

seur <- CreateSeuratObject(counts=data, project = opt$project, min.cells = 3, min.features = 10)

seur$Sample <- opt$sample

if (!is.na(opt$metadata)) {
  metadata <- read.csv(opt$metadata)
  index <- which(metadata[,grep('sample', colnames(metadata), ignore.case=T)] == opt$sample)
  if (length(index) > 0) {
    for (header in grep('sample', colnames(metadata), ignore.case=T, invert=T, value=T)) {
      seur[[header]] <- metadata[index,header]
    }
  }
}

seur$matrix_source <- opt$`matrix-source`

dir.create(opt$workdir, recursive=TRUE)
setwd(opt$workdir)

figures <- list()

## ----Pre-Filter Gene Plot----
seur[["percent.mito"]] <- PercentageFeatureSet(seur, pattern="^[Mm][Tt]-")
seur[["percent.mito"]] <- PercentageFeatureSet(seur, pattern="^[Mm][Tt]-")
seur[["percent.rps"]] <- PercentageFeatureSet(seur, pattern="^R[Pp][Ss]")
seur[["percent.rpl"]] <- PercentageFeatureSet(seur, pattern="^R[Pp][Ll]")

plot1 <- FeatureScatter(seur, group.by='Sample', feature1 = "nCount_RNA", feature2 = "percent.mito") + NoLegend()
plot2 <- FeatureScatter(seur, group.by='Sample', feature1 = "nCount_RNA", feature2 = "nFeature_RNA") + NoLegend()
plot3 <- FeatureScatter(seur, group.by='Sample', feature1 = "nFeature_RNA", feature2 = "percent.mito") + NoLegend()

png("PreFilter_Gene_Plot.png", height=5, width=15, units='in', res=300)
plot1+plot3+plot2
dev.off()

figures$PreFilter_Gene_Plot <- plot1+plot2


## ----Cell Quality Thresholds - Default----
defaultThreshold <- function(seur) {
  thresh <- list()
  thresh['nFeature_RNA_low'] <- expm1(median(log1p(seur$nFeature_RNA)) - 3*mad(log1p(seur$nFeature_RNA))) %>% round
  thresh['nFeature_RNA_high'] <- expm1(median(log1p(seur$nFeature_RNA)) + 3*mad(log1p(seur$nFeature_RNA))) %>% round
  thresh['nCount_RNA_low'] <- expm1(median(log1p(seur$nCount_RNA)) - 3*mad(log1p(seur$nCount_RNA))) %>% round
  thresh['nCount_RNA_high'] <- expm1(median(log1p(seur$nCount_RNA)) + 3*mad(log1p(seur$nCount_RNA))) %>% round
  thresh['percent.mito_high'] = min(expm1(median(log1p(seur$percent.mito)) + 3*mad(log1p(seur$percent.mito))) %>% round(digits=2), 100)

  return(thresh)
}

thresh <- defaultThreshold(seur)
threshold_sources <- setNames(rep('automatic 3 MAD calculation', length(thresh)), names(thresh))
if (!is.na(opt$filterfile)){
  thresholds <- read.csv(opt$filterfile)
  index <- grep("Sample", colnames(thresholds), ignore.case=T)
  if (sum(thresholds[,index] == opt$sample) == 1) {
    thresh_orig <- thresholds[which(thresholds[,index] == opt$sample),]
    thresh_orig[index] <- NULL

    threshold_columns <- grep(
      '_(high|low)$', names(thresh_orig),
      ignore.case=TRUE, value=TRUE
    )

    if (opt$multiome) {
      # One ARC filter CSV may contain thresholds for both assays.
      metrics <- sub('_(high|low)$', '', threshold_columns, ignore.case=TRUE)
      threshold_columns <- threshold_columns[metrics %in% colnames(seur[[]])]
    }
    for (column in threshold_columns) {
      value <- thresh_orig[[column]]
      if (is.na(value) || trimws(as.character(value)) == "") next

      value <- suppressWarnings(as.numeric(as.character(value)))
      if (is.na(value)) {
        stop(sprintf("Sample '%s': threshold '%s' must be numeric.",
                     opt$sample, column))
      }

      metric <- sub('_(high|low)$', '', column, ignore.case=TRUE)
      direction <- tolower(sub('.*_', '', column))
      threshold_name <- paste(metric, direction, sep='_')
      thresh[[threshold_name]] <- value
      threshold_sources[[threshold_name]] <- sprintf("CSV '%s', column '%s'", opt$filterfile, column)
    }
  }
}

# Validate the final bounds after applying all manual overrides.
for (low in grep('_low$', names(thresh), value=TRUE)) {
  high <- sub('_low$', '_high', low)
  if (!(high %in% names(thresh))) next

  if (!isTRUE(thresh[[high]] > thresh[[low]])) {
    stop(
      paste(
        paste("Sample:", opt$sample),
        paste(high, "=", thresh[[high]], "from", threshold_sources[[high]]),
        paste(low, "=", thresh[[low]], "from", threshold_sources[[low]]),
        "The high cutoff must be greater than the low cutoff.",
        "Provide or update --filter with corrected bounds.",
        sep = "\n"
      ),
      call. = FALSE
    )
  }
}

# Apply thresholds only after all manual overrides have been merged.
cellsToRemove <- character()
cells_flagged <- setNames(integer(length(thresh)), names(thresh))
for (i in names(thresh)) {
  colname <- sub('_(high|low)$', '', i)
  if (endsWith(i, '_low')) {
    flagged <- colnames(seur)[which(seur[[colname]] < thresh[[i]])]
  } else {
    flagged <- colnames(seur)[which(seur[[colname]] > thresh[[i]])]
  }
  cellsToRemove <- union(cellsToRemove, flagged)
  cells_flagged[[i]] <- length(flagged)
}

filter_diagnostics <- data.frame(
  criterion = names(thresh),
  cutoff = unlist(thresh, use.names = FALSE),
  source = unname(threshold_sources[names(thresh)]),
  cells_flagged = unname(cells_flagged),
  cells_passing = ncol(seur) - unname(cells_flagged)
)
write.csv(filter_diagnostics, 'filter_diagnostics.csv', row.names=FALSE)

thresh['initialCellCount'] <- dim(seur)[2]
thresh['numCellsRemove'] <- length(cellsToRemove)
thresh['pctCellsRemove'] <- length(cellsToRemove) / dim(seur)[2] * 100
thresh['finalCellCount'] <- thresh[['initialCellCount']] - thresh[['numCellsRemove']]

write.csv(thresh, 'cell_filter_info.csv', row.names=FALSE)

## ----Pre-Filter RNA Violin Plot-------
doVlnPlot <- function(aspect, seur, thresh=c(), group='Sample') {
  temp_plot <- VlnPlot(seur, group.by=group, features=aspect, pt.size=0) + geom_boxplot(width=0.2, position=position_dodge(0.9), outlier.size=1) + NoLegend()
  if (length(grep(paste0('^', aspect, '_low$'), names(thresh), ignore.case=T)) > 0) {
    try(
      temp_plot <- temp_plot + geom_hline(yintercept=thresh[grep(paste0('^', aspect, '_low$'), names(thresh), ignore.case=T)][[1]], linetype="dashed")
    )
  }
  if (length(grep(paste0('^', aspect, '_high$'), names(thresh), ignore.case=T)) > 0) {
    try(
      temp_plot <- temp_plot + geom_hline(yintercept=thresh[grep(paste0('^', aspect, '_high$'), names(thresh), ignore.case=T)][[1]], linetype="dashed")
    )
  }
  return(temp_plot)
}

plots <- sapply(c("nFeature_RNA", "nCount_RNA", "percent.mito"), function(x) doVlnPlot(aspect=x, seur=seur, thresh=thresh))

png("PreFilter_VlnPlot_RNA.png", height=7, width=7, units='in', res=300)
do.call("grid.arrange", c(plots, nrow=1))
dev.off()

figures$PreFilter_VlnPlot_RNA <- do.call("grid.arrange", c(plots, nrow=1))


plots <- sapply(c("percent.rpl", "percent.rps"), function(x) doVlnPlot(aspect=x, seur=seur, thresh=thresh))

png("PreFilter_VlnPlot_Ribo.png", height=7, width=5, units='in', res=300)
do.call("grid.arrange", c(plots, nrow=1))
dev.off()

if (thresh[['finalCellCount']] == 0) {
  stop(sprintf(
    "Sample '%s': QC flagged all %d of %d cells. Skipping UMAP. Check the saved violin plots and filter_diagnostics.csv.",
    opt$sample, thresh[['numCellsRemove']], thresh[['initialCellCount']]
  ), call.=FALSE)
}

## ----Pre-Filter UMAP Plot-------
seur <- NormalizeData(seur, normalization.method = "LogNormalize", scale.factor = 10000)
seur <- FindVariableFeatures(seur, selection.method = "vst", nfeatures = 2000)
all.genes <- rownames(seur)
seur <- ScaleData(seur, features = all.genes)
seur <- RunPCA(seur, features = VariableFeatures(object = seur))
seur <- FindNeighbors(seur, dims = 1:30)
seur <- RunUMAP(seur, reduction = 'pca', dims = 1:30, assay = 'RNA')
seur <- FindClusters(seur, resolution = 0.8, algorithm=3, verbose = FALSE)

png("PreFilter_UMAP_RNA.png", width=1800, height=1600, res = 300)
DimPlot(seur, reduction='umap', label = TRUE) + ggtitle("Pre-Filter UMAP") + theme(plot.title = element_text(hjust=0.5))
dev.off()

figures$PreFilter_UMAP_RNA_Filter <- DimPlot(
  seur, reduction='umap', label=FALSE,
  cells.highlight=list("Filtered Cells"=cellsToRemove)
) + scale_color_manual(
  values=c("Unselected"="grey", "Filtered Cells"="#DE2D26"),
  labels=c("Unselected"="Kept Cells", "Filtered Cells"="Filtered Cells")
) + ggtitle("Pre-Filter UMAP - Filtered Cells") + theme(plot.title = element_text(hjust = 0.5))

png("PreFilter_UMAP_RNA_Filter.png", width=1800, height=1600, res = 300)
print(figures$PreFilter_UMAP_RNA_Filter)
dev.off()

figures$PreFilter_UMAP_RNA <- DimPlot(seur, reduction='umap', label = TRUE) + ggtitle("Pre-Filter UMAP") + theme(plot.title = element_text(hjust=0.5))

ggsave("PreFilter_UMAP_nCount_RNA.png", FeaturePlot(seur, features='nCount_RNA') + ggtitle("Pre-Filter UMAP - nCount_RNA") + theme(plot.title = element_text(hjust=0.5)), width=6, height=5.3, dpi=300)
ggsave("PreFilter_UMAP_nFeature_RNA.png", FeaturePlot(seur, features='nFeature_RNA') + ggtitle("Pre-Filter UMAP - nFeature_RNA") + theme(plot.title = element_text(hjust=0.5)), width=6, height=5.3, dpi=300)
ggsave("PreFilter_UMAP_percent.mito.png", FeaturePlot(seur, features='percent.mito') + ggtitle("Pre-Filter UMAP - percent.mito") + theme(plot.title = element_text(hjust=0.5)), width=6, height=5.3, dpi=300)
ggsave("PreFilter_UMAP_percent.rpl.png", FeaturePlot(seur, features='percent.rpl') + ggtitle("Pre-Filter UMAP - percent.rpl") + theme(plot.title = element_text(hjust=0.5)), width=6, height=5.3, dpi=300)
ggsave("PreFilter_UMAP_percent.rps.png", FeaturePlot(seur, features='percent.rps') + ggtitle("Pre-Filter UMAP - percent.rps") + theme(plot.title = element_text(hjust=0.5)), width=6, height=5.3, dpi=300)



if (length(cellsToRemove) > 0) {
  seur <- subset(seur, cells = setdiff(colnames(seur), cellsToRemove))
} else {
  message("No cells flagged for removal; skipping subset")
}

## ----Post-Filter Gene Plot----
#Post-Filter Plots
plot1 <- FeatureScatter(seur, group.by='Sample', feature1 = "nCount_RNA", feature2 = "percent.mito") + NoLegend()
plot2 <- FeatureScatter(seur, group.by='Sample', feature1 = "nCount_RNA", feature2 = "nFeature_RNA") + NoLegend()
plot3 <- FeatureScatter(seur, group.by='Sample', feature1 = "nFeature_RNA", feature2 = "percent.mito") + NoLegend()
png("PostFilter_Gene_Plot.png", height=5, width=10, units='in', res=300)
plot1+plot3+plot2
dev.off()

figures$PostFilter_Gene_Plot <- plot1+plot2


## ----Post-Filter RNA Violin Plot-------
Idents(seur) <- 'Sample'
plots <- sapply(c("nFeature_RNA", "nCount_RNA", "percent.mito"), function(x) doVlnPlot(aspect=x, seur=seur))
png("PostFilter_VlnPlot_RNA.png", height=7, width=7, units='in', res=300)
do.call("grid.arrange", c(plots, nrow=1))
dev.off()

figures$PostFilter_VlnPlot_RNA <- VlnPlot(seur, features = c("nFeature_RNA", "nCount_RNA", "percent.mito"), ncol = 3)

plots <- sapply(c("percent.rpl", "percent.rps"), function(x) doVlnPlot(aspect=x, seur=seur, thresh=thresh))

png("PostFilter_VlnPlot_Ribo.png", height=7, width=5, units='in', res=300)
do.call("grid.arrange", c(plots, nrow=1))
dev.off()


## ----RNA Normalizing and Clustering----
seur <- NormalizeData(seur, normalization.method = "LogNormalize", scale.factor = 10000)
seur <- FindVariableFeatures(seur, selection.method = "vst", nfeatures = 2000)
all.genes <- rownames(seur)
seur <- ScaleData(seur, features = all.genes)
seur <- RunPCA(seur, npcs=50, features = VariableFeatures(object = seur))
seur <- FindNeighbors(seur, dims = 1:30)
seur <- RunUMAP(seur, reduction = 'pca', dims = 1:30, assay = 'RNA')


ggsave("PostFilter_UMAP_nCount_RNA.png", FeaturePlot(seur, features='nCount_RNA') + ggtitle("Post-Filter UMAP - nCount_RNA") + theme(plot.title = element_text(hjust=0.5)), width=6, height=5.3, dpi=300)
ggsave("PostFilter_UMAP_nFeature_RNA.png", FeaturePlot(seur, features='nFeature_RNA') + ggtitle("Post-Filter UMAP - nFeature_RNA") + theme(plot.title = element_text(hjust=0.5)), width=6, height=5.3, dpi=300)
ggsave("PostFilter_UMAP_percent.mito.png", FeaturePlot(seur, features='percent.mito') + ggtitle("Post-Filter UMAP - percent.mito") + theme(plot.title = element_text(hjust=0.5)), width=6, height=5.3, dpi=300)
ggsave("PostFilter_UMAP_percent.rpl.png", FeaturePlot(seur, features='percent.rpl') + ggtitle("Post-Filter UMAP - percent.rpl") + theme(plot.title = element_text(hjust=0.5)), width=6, height=5.3, dpi=300)
ggsave("PostFilter_UMAP_percent.rps.png", FeaturePlot(seur, features='percent.rps') + ggtitle("Post-Filter UMAP - percent.rps") + theme(plot.title = element_text(hjust=0.5)), width=6, height=5.3, dpi=300)


coord <- Embeddings(seur, reduction='pca')[,1:30]
d <- dist(coord, method="euclidean")
for(resolution in c(0.1, seq(0.2,1.0,0.2), 1.5, 2.0)){
  seur <- FindClusters(seur, resolution = resolution)

  #Calculate silhouette scores and generate plots
  try({
    clusters <- Idents(seur)
    sil<-silhouette(as.numeric(clusters), dist=d)
    write.csv(sil, paste0('SilhouetteResult_res.', resolution, '.csv'), row.names=F, quote=F)
    pdf(paste0("SilhouettePlot_res.",resolution,".pdf"))
    print(plot(sil, col=as.factor(clusters[order(clusters, decreasing=FALSE)]), main=paste("Silhouette plot of Seurat clustering - resolution ", resolution, sep=""), lty=2))
    print(abline(v=mean(sil[,3]), col="red4", lty=2))
    dev.off()
  })
}

## ----Elbow Plot----
png("ElbowPlot.png", height=7, width=7, units='in', res=300)
ElbowPlot(seur, ndims=50)
dev.off()

figures$ElbowPlot <- ElbowPlot(seur)

## ----UMAP Plots----
for (resolution in grep('_res.', colnames(seur@meta.data), value=T)) {
  png(paste0("UMAP_", gsub("_snn", "", resolution), ".png"), width=1800, height=1600, res = 300)
  print(DimPlot(seur, reduction='umap', group.by=resolution, label=TRUE) + ggtitle(paste0("UMAP ", gsub("_snn_", " - ", resolution))) + theme(plot.title = element_text(hjust = 0.5)))
  dev.off()
  figures[[paste0("UMAP_", gsub("_snn", "", resolution))]] <- DimPlot(seur, reduction='umap', group.by=resolution, label=TRUE) + ggtitle(paste0("UMAP ", gsub("_snn_", " - ", resolution))) + theme(plot.title = element_text(hjust = 0.5))
}


saveRDS(seur, 'seur_cluster.rds')
#saveRDS(figures, 'seur_figures.rds')

writeLines(capture.output(devtools::session_info()), 'sessionInfo.txt')
