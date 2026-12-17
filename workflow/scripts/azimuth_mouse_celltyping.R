library(Seurat)
library(Azimuth)
#library(SeuratData)
library(ggplot2)
library(optparse)
library(cowplot)
library(gtable)
library(patchwork)

option_list <- list(
  make_option(c("-r", "--rds"), type='character', action='store', default=NA,
              help="Path to the Seurat RDS object"),
  make_option(c("-w", "--workdir"), type='character', action='store', default=NA,
              help="Path to the working directory"),
  make_option(c("-o", "--output"), type='character', action='store', default=NA,
              help="Name of RDS object to be used to save file"),
  make_option(c("-m", "--metadata"), type='character', action='store', default="project",
              help="Name of file to save Seurat metadata as"),
  make_option(c("--ref"), type='character', action='store', default="Pansci",
	      help='Path to the Azimuth compatible reference to use')
)
opt <- parse_args(OptionParser(option_list=option_list))

#source('/data/chenv3/github/cell-seek/workflow/scripts/local_Azimuth.R')
#source('/data/chenv3/github/cell-seek/workflow/scripts/patch_Azimuth.R')

seur <- readRDS(opt$rds)

seur <- RunAzimuth(seur, reference = opt$ref)


groups <- grep('score', grep('predicted.Main', names(seur@meta.data), value=TRUE), value=TRUE, invert=TRUE)

## ----Create Working Directory, include=FALSE-----------------------------------------
dir.create(opt$workdir, recursive=TRUE)


## ----Change Working Directory, include=FALSE-----------------------------------------
setwd(opt$workdir)


#p2 <- DimPlot(pbmcsca, group.by = "Method")
#p1 + p2

legend_dim <- function(plot) {
  leg <- cowplot::get_legend(plot)
  labels <- gtable::gtable_filter(leg$grobs[[1]], "label")
  c(
    length(unique(labels$layout$t)),
    length(unique(labels$layout$l))
  )
}


for (group in groups) {
  p1 <- DimPlot(seur, group.by = group, label = TRUE, label.size = 3, repel = TRUE, raster = TRUE)
  width <- min(5+((max(nchar(seur@meta.data[,group]))*30)*legend_dim(p1)[2])/300, 100)
  #width <- 1200+400*round(dim(unique(seur[[group]]))[[1]]/12)
  png(sprintf('UMAP_RNA_%s.png', group), width=width*300, height=1600, res = 300)
  print(DimPlot(seur, group.by = group, label = TRUE, label.size = 3, repel = TRUE, raster = TRUE))
  dev.off()

  png(sprintf('CellScoreViolinPlot_%s.png', group), width=min(1200+800*round(dim(unique(seur[[group]]))[[1]]/12), 30000), height=1600, res = 300)
  print(VlnPlot(seur, features=paste0(group, '.score'), group.by=group))
  dev.off()

  write.table(table(seur[[group]]), sprintf("%s_Count.csv", group), quote=FALSE, row.names=FALSE, col.names=FALSE, sep=',')

  png(sprintf('FeaturePlot_%s.score.png', group), width=7, height=7, units='in', res = 300)
  print(FeaturePlot(seur, features=paste0(group, '.score')))
  dev.off()
  
  if (dim(unique(seur[['orig.ident']]))[[1]] > 1) {
    cols = ceiling(sqrt(length(unique(seur$orig.ident))))
    rows = length(unique(seur$orig.ident)) / cols

    png(paste0('UMAP_RNA_', group, '_Split.png'), width=min(width+1300*cols, 30000), height=min((1300*rows)+300, 30000), res = 300)
    print(DimPlot(seur, group.by = group, split.by = 'orig.ident', ncol= cols, label = TRUE, label.size = 3, repel = TRUE, raster = TRUE) + ggtitle("PBMC"))
    dev.off()
  }

  cluster_ids <- seur@meta.data[,group] |> unique() |> sort()
  rows = length(cluster_ids)|> sqrt() |> ceiling()
  cols = ceiling(length(cluster_ids) / rows)
  plot_list <- lapply(cluster_ids, function(cl) {
  DimPlot(seur, cells.highlight = colnames(seur)[which(FetchData(object=seur, vars=group) == cl)],
          cols.highlight = "dodgerblue", cols = "lightgray") +
    NoLegend() + ggtitle(paste("", cl))
  })
  ggsave(sprintf('UMAP_RNA_%s_HighlightCellTypes.png', group), wrap_plots(plot_list, ncol=cols), dpi=300, height=min(49, rows*4), width=min(49, cols*4), limitsize=FALSE)
}

png(sprintf('FeaturePlot_mapping.score.png'), width=7, height=7, units='in', res = 300)
print(FeaturePlot(seur, features='mapping.score'))
dev.off()
  

if (!is.na(opt$output)) {
  saveRDS(seur, file = opt$output)
}

write.csv(seur@meta.data, opt$metadata)

writeLines(capture.output(sessionInfo()), 'celltyping_sessionInfo.txt')
