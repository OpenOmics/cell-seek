library(optparse)


option_list <- list(
  make_option(c("-m", "--metadatafiles"), type='character', action='store', default=NA,
              help="List of netadata csv files to combine"), 
  make_option(c("-o", "--output"), type='character', action='store', default="combined_metadata.csv",
              help="Name of csv output file")
)
opt <- parse_args(OptionParser(option_list=option_list))


file_list <- strsplit(opt$metadatafiles, ',')[[1]]

write.csv(do.call(rbind, lapply(file_list, function(x) {
					df <- read.csv(x, row.names=1)
					rownames(df) <- sprintf('%s_%s', df$Sample, rownames(df))
					return(df)
})), opt$output)
