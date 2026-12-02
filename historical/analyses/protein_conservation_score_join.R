# Source block links the named PhastCons/PhyloP coverage means to detected master IDs. Exact bigWig and BED construction not replayed.
# Source: E14:34-42
# Selected source for inspection. Execute only in a prepared scratch directory with no outputs/ directory.
stopifnot(!file.exists("outputs"), dir.create("outputs", mode = "0700"))
suppressPackageStartupMessages(library(tidyverse))
quant_mat <- readRDS("inputs/PROT_QUANT_GROUPS")
conservation <- readRDS("inputs/SAVED_CONSERVATION_TRACK_SUMMARIES")
dat <- data.frame(
  orf_id = gsub(":","_",gsub("[|]","_",conservation[[1]]$region)),
  phastcons = conservation[["phastcons"]]$mean0,
  phylop = conservation[["phylop"]]$mean0
)
dat <- dat[dat$orf_id %in% rownames(quant_mat),]
saveRDS(dat,"outputs/recognizedProteinConservation.RDS")
