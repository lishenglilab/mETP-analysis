# ORF class and start-codon PhastCons distributions. Exact upstream track/interval bundle and plotted complete-case scope remain bounded.
# Source: E14:122-157
args <- commandArgs(TRUE)
if (identical(args,"--help")) { cat("Usage: Rscript protein_conservation_strata.R PROT_CONSERVATION ORF_CLASS_V2 PEP_INFO_HISTORICAL OUTPUT_DIR\n"); quit(save="no") }
stopifnot(length(args)==4L, all(file.exists(head(args,-1L))), !file.exists(tail(args,1L)))
out <- tail(args,1L)
stopifnot(dir.create(out,recursive=TRUE))
suppressPackageStartupMessages(library(tidyverse))
dat <- readRDS(args[1L])
filtered_orf <- readRDS(args[2L])
filtered_orf$orfname <- gsub("[|]","_",gsub(":","_",filtered_orf$orfname))
pepInfo <- readRDS(args[3L])
pepInfo$pepID <- pepInfo$pepID %>% gsub("[|]","_",.) %>% gsub(":","_",.)
pepInfo$pepLen <- ifelse(nchar(pepInfo$pepSeq) > 100,">100AA","<=100AA")

dat <- left_join(dat,filtered_orf[,c("orfname","classification_v2")],by = c("orf_id" = "orfname"))
dat <- left_join(dat,pepInfo[,c("pepID","ini_codon")],by = c("orf_id" = "pepID"))

orf_type_score <- dat %>% filter(classification_v2 != "Canonical") %>%
  group_by(classification_v2) %>%
  summarise(phastcons = median(phastcons)) %>%
  .[order(.$classification_v2),] %>% .$phastcons
ini_codon_score <- dat %>%
  group_by(ini_codon) %>%
  summarise(phastcons = median(phastcons)) %>%
  .[order(.$ini_codon),] %>% .$phastcons

pdf(file.path(out,"conservationPhastConsDensityDiffProteinTypeIniCodon.pdf"),height = 5,width = 8)
print(ggplot(dat[dat$classification_v2 != "Canonical",],aes(x = phastcons, color = classification_v2)) +
  geom_density() +
  scale_color_brewer(palette = "Set3") +
  theme_classic() +
  geom_vline(xintercept=orf_type_score,
             colour=RColorBrewer::brewer.pal(10, "Set3"),
             linetype="dashed"))
print(ggplot(dat,aes(x = phastcons, color = ini_codon)) +
  geom_density() +
  scale_color_brewer(palette = "Set3") +
  theme_classic() +
  geom_vline(xintercept=ini_codon_score,
             colour=RColorBrewer::brewer.pal(4, "Set3"),
             linetype="dashed"))
dev.off()
