library(AzimuthAPI)
library(Seurat)
library(ggplot2)
library(dplyr)
library(optparse)
library(reticulate)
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
	      help="Name of file to save Seurat metadata as")
)
opt <- parse_args(OptionParser(option_list=option_list))

#Sys.unsetenv("RETICULATE_PYTHON")
#use_python('/data/NHLBI_IDSS/dev/cell-seek-test/cellranger10.1/panhumanpy/python/bin/python', required=TRUE)
#Sys.setenv(RETICULATE_PYTHON='/data/NHLBI_IDSS/dev/cell-seek-test/cellranger10.1/panhumanpy/python/bin/python')

seur <- readRDS(opt$rds)
seur <- ANNotate(seur)

## ----Create Working Directory, include=FALSE-----------------------------------------
dir.create(opt$workdir, recursive=TRUE)


## ----Change Working Directory, include=FALSE-----------------------------------------
setwd(opt$workdir)

if (!is.na(opt$output)) {
  saveRDS(seur, file = opt$output)
}

write.csv(seur@meta.data, opt$metadata)

ggsave(filename = "Histogram_final_level_confidence.png", ggplot(seur@meta.data, aes(x = final_level_confidence)) + geom_histogram(bins = 20, fill = "skyblue") + labs(x = "Softmax probability", y = "Count", title = "Histogram of Softmax Probabilities") + theme_bw(), dpi=300)

ggsave(filename = "FeaturePlot_final_level_confidence.png", plot = FeaturePlot(seur, features = "final_level_confidence"), dpi = 300)

legend_dim <- function(plot) {
  leg <- cowplot::get_legend(plot)
  labels <- gtable::gtable_filter(leg$grobs[[1]], "label")
  c(
    length(unique(labels$layout$t)),
    length(unique(labels$layout$l))
  )
}



for (group in c('final_level_labels', 'azimuth_medium', 'azimuth_fine')) {
  write.table(table(seur[[group]]), sprintf("%s_Count.csv", group), quote=FALSE, row.names=FALSE, col.names=FALSE, sep=',')

  bmcite_qc <- PrepLabel(seur, group, sprintf("%s_filtered", group), cutoff = 20)
  p1 <- DimPlot(bmcite_qc, group.by = sprintf("%s_filtered", group), label.size = 3, label = T, repel=T)
  width <- 6+((max(sapply(bmcite_qc[[sprintf("%s_filtered", group)]] |> unique(), nchar))*30)*legend_dim(p1)[2])/300
  ggsave(filename = sprintf("UMAP_%s_filtered-20.png", group), plot = p1, dpi = 300, limitsize=FALSE, width=min(50, width))

  cluster_ids <- bmcite_qc@meta.data[,sprintf("%s_filtered", group)] |> unique() |> sort()
  rows = length(cluster_ids)|> sqrt() |> ceiling()
  cols = ceiling(length(cluster_ids) / rows)
  plot_list <- lapply(cluster_ids, function(cl) {
  DimPlot(bmcite_qc, cells.highlight = colnames(bmcite_qc)[which(FetchData(object=bmcite_qc, vars=sprintf("%s_filtered", group)) == cl)],
          cols.highlight = "dodgerblue", cols = "lightgray") +
    NoLegend() + ggtitle(paste("", cl))
  })
  ggsave(sprintf('UMAP_%s_filtered-20_HighlightCellType.png', group), wrap_plots(plot_list, ncol=cols), dpi=300, height=min(49, rows*4), width=min(49, cols*4), limitsize=FALSE)
}

plots <- make_azimuth_QC_heatmaps(bmcite_qc)

dir.create("Heatmaps", recursive=TRUE)

for (group in names(plots)) {
  ggsave(filename = sprintf("Heatmaps/Heatmap_%s.png", group), plot = plots[[group]], dpi = 300)
}

writeLines(capture.output(sessionInfo()), 'celltyping_sessionInfo.txt')
