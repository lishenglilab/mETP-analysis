args <- commandArgs(TRUE)
if (identical(args, "--help")) { cat("Usage: Rscript s18b.R EXON_WIDTH_FREQUENCIES OUTPUT_DIR\n"); quit(save="no") }
if (length(args) != 2L) stop("See --help")
names(args) <- c('EXON_WIDTH_FREQUENCIES', "output")
stopifnot(all(file.exists(args[names(args) != "output"])))
out <- args[["output"]]
stopifnot(!file.exists(out), dir.create(out, recursive=TRUE))
suppressPackageStartupMessages(library(ggplot2))

plot_s18b <- function(input, pdf_output, qc_output) {
  freq <- read.delim(input, stringsAsFactors=FALSE)
  stopifnot(identical(names(freq),c('chemistry','exon_bp','n')), !anyDuplicated(freq[c('chemistry','exon_bp')]), all(freq$n>0), all(freq$exon_bp>0), sum(freq$n)==2647343)
  levels <- c('m6a','m5c','psu','m5c_m6a','m6a_psu','m5c_psu','m5c_m6a_psu','none')
  expected_n <- c(90775,51590,261817,20876,97748,79959,69767,1974811)
  expected_median <- c(188,118,129,165,252,117,219,125)
  colors <- setNames(c('#00BA38','#F8766D','#619CFF','#E18727','#7876B1','#6F99AD','#FFDC91','grey'),levels)
  labels <- c('m6A','m5C','\u03a8','m6A + m5C','m6A + \u03a8','m5C + \u03a8','m6A + m5C + \u03a8','None')
  capped <- transform(freq,width=pmin(exon_bp,5000))
  bounds <- range(capped$width)
  summaries <- list()
  check_density <- function(name, data) {
    compact <- aggregate(n~width,data,sum)
    expanded <- rep.int(compact$width,compact$n)
    bw <- bw.nrd0(expanded)
    reference <- density(expanded,bw='nrd0',from=bounds[1],to=bounds[2],n=512)
    candidate <- density(compact$width,weights=compact$n/sum(compact$n),bw=bw,from=bounds[1],to=bounds[2],n=512)
    err <- max(abs(candidate$y-reference$y))
    stopifnot(max(abs(candidate$x-reference$x))<1e-12,err<1e-12,abs(reference$bw-bw)<1e-12)
    summaries[[name]] <<- data.frame(chemistry=name,n=sum(data$n),median_bp=median(rep.int(data$exon_bp,data$n)),n_capped=sum(data$n[data$exon_bp>5000]),bandwidth_bp=bw,weighted_vs_expanded_max_error=err,curve_points=length(candidate$x),from_bp=bounds[1],to_bp=bounds[2])
    data.frame(chemistry=name,x=candidate$x,y=candidate$y)
  }
  all_curve <- check_density('all',capped)
  curves <- do.call(rbind,lapply(levels,function(g) check_density(g,capped[capped$chemistry==g,])))
  stats <- do.call(rbind,summaries)
  stopifnot(all(stats$n[-1]==expected_n),all(stats$median_bp[-1]==expected_median))
  curves$chemistry <- factor(curves$chemistry,levels=levels)
  p <- ggplot() +
    geom_line(data=all_curve,aes(x,y,color='all'),linewidth=.5) +
    geom_line(data=curves,aes(x,y,color=chemistry),linewidth=.55) +
    scale_color_manual(values=c(all='black',colors),breaks=c('all',levels),labels=c('All intervals',labels)) +
    scale_x_continuous(breaks=seq(0,5000,1000)) +
    labs(x='Exon length (bp, capped at 5,000)',y='Density',color='Modification pattern') +
    theme_classic(base_size=12)
  # Confirm that the historical ggplot stat uses the same range and 512 evaluation points.
  expanded <- data.frame(width=rep.int(capped$width,capped$n),chemistry=factor(rep.int(capped$chemistry,capped$n),levels=levels))
  hist <- ggplot(expanded) + geom_density(aes(x=width)) + geom_density(aes(x=width,color=chemistry))
  gb <- ggplot_build(hist)$data
  gerr <- max(abs(gb[[1]]$density-all_curve$y),abs(gb[[2]]$density-curves$y))
  stopifnot(identical(nrow(gb[[1]]),512L),nrow(gb[[2]])==4096L,max(abs(gb[[1]]$x-all_curve$x),abs(gb[[2]]$x-curves$x))<1e-10,gerr<1e-12)
  stats$historical_ggplot_max_error <- gerr
  stats$ggplot2_version <- as.character(packageVersion('ggplot2'))
  stats$R_version <- as.character(getRversion())
  ggsave(pdf_output,p,width=14,height=6,device=cairo_pdf)
  write.table(stats,qc_output,sep='\t',quote=FALSE,row.names=FALSE)
  invisible(stats)
}

plot_s18b(args[["EXON_WIDTH_FREQUENCIES"]],file.path(out,"S18B.pdf"),file.path(out,"S18B_density_qc.tsv"))
