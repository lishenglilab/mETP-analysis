library(getopt)

spec <- matrix(
  c("coverage","c",1,"character","Coverage bed file",
    "transcript_len","l",1,"character","Transcript length RDS file",
    "outpath","o",1,"character","Output directory",
    "name","n",2,"character","Output file name, default will be 'coverage.RDS'",
    "help","h",0,"logical","This is Help!"),
  byrow=TRUE, ncol=5)

opt <- getopt(spec=spec)

if( !is.null(opt$help) || is.null(opt$coverage) || is.null(opt$transcript_len) || is.null(opt$outpath) ){
  cat(paste(getopt(spec=spec, usage = T), "\n"))
  quit()
}

if( is.null(opt$name) ){
  opt$name <- "coverage.RDS"
}

library(tidyverse)
coverage <- data.table::fread(opt$coverage)
tl <- readRDS(opt$transcript_len)

coverage <- coverage %>% group_by(V1) %>% top_n(1,V3)
coverage <- left_join(coverage,tl,by = c("V2" = "transcript_id"))
coverage <- na.omit(coverage)
coverage$cov_ratio <- coverage$V3 / coverage$transcript_len
coverage <- coverage %>% group_by(V1) %>% top_n(1,cov_ratio)

saveRDS(coverage,paste0(opt$outpath,"/",opt$name))
