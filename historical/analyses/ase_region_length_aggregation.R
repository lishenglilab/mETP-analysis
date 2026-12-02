# Historical strict >0.5 and sample/transcript/event/role grouping. Aggregation output differs from S18B.
# Source: D01:186-213
# Selected source for inspection. Execute only in a prepared scratch directory with no outputs/ directory.
stopifnot(!file.exists("outputs"), dir.create("outputs", mode = "0700"))
suppressPackageStartupMessages(library(tidyverse))
mapping_e_i <- readRDS("inputs/H2-MAP")
mapping_e_i <- bind_rows(mapping_e_i)
e_m_stat <- mapping_e_i %>%
  mutate(
    mod_type = substring(
      mod_id,nchar(mod_id) - 2
    )
  ) %>%
  filter(fraction > 0.5) %>%
  group_by(sample_id,transcript_id,event_id,event_type,exon_type) %>%
  summarise(
    m6a = sum(mod_type == "m6a"),
    m5c = sum(mod_type == "m5c"),
    psu = sum(mod_type == "psu"),
    exon_length = unique(exon_length)
  ) %>% unique()
e_m_stat <- e_m_stat %>% mutate(
  mod_stat = case_when(
    (m6a > 0 & m5c == 0 & psu == 0) ~ "m6a",
    (m6a == 0 & m5c > 0 & psu == 0) ~ "m5c",
    (m6a == 0 & m5c == 0 & psu > 0) ~ "psu",
    (m6a > 0 & m5c > 0 & psu == 0) ~ "m6a & m5c",
    (m6a > 0 & m5c == 0 & psu > 0) ~ "m6a & psu",
    (m6a == 0 & m5c > 0 & psu > 0) ~ "m5c & psu",
    (m6a > 0 & m5c > 0 & psu > 0) ~ "m6a & m5c & psu"
  )
)
saveRDS(e_m_stat,"outputs/e_m_stat.RDS")
