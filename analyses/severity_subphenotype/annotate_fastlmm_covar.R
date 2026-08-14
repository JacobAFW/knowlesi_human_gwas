#!/usr/bin/env Rscript
# annotate_fastlmm_covar.R — sub-phenotype variant of the fastLMM annotation block
# from imputation_1000G.Rmd (the block that builds full_annotation_covar.tsv).
# Reads the plotter's covar hit tables in cwd and writes, in the SAME column
# format as the main severity scan (so the local new-vs-overlap join is a clean
# rsID match):
#   full_annotation_covar.tsv          (lead_snp, is_imputed, rsID, Chr, Pos, PValue, ...)
#   imputed_snps_no_lead_covar.tsv
#
# ONE deliberate difference from the parent block: the parent read the sug file
# with `skip = 11`. That is an artefact that silently drops the first 11 rows —
# harmless on the big main scan, but it would delete real hits from the small
# sub-phenotype scans. We read sig AND sug with skip = 0. The OUTPUT columns are
# identical to the main scan; only the (correct) row set differs. Guards added so
# a phenotype with zero hits writes an empty, correctly-headed table.
suppressPackageStartupMessages(library(tidyverse))

axiom_anno <- "/g/data/pq84/malaria/Parasite_and_human_genetic_risk_factors_for_Pk_malaria/human_genomics/axiom_array/data/axiom_lib_data/"

sig_f <- "sig_snps_testing_K0_ld_covar.txt"
sug_f <- "sug_snps_testing_K0_ld_covar.txt"

read_hits <- function(f, thr) {
  if (!file.exists(f) || file.info(f)$size == 0) return(tibble())
  x <- suppressWarnings(read_tsv(f, col_names = FALSE, show_col_types = FALSE))
  if (nrow(x) == 0) return(tibble())
  x %>% select(rsID = X4, Chr = X5, Pos = X7, PValue = X8,
               SnpWeight = X9, SnpWeightSE = X10, EffectSize = X11) %>%
    add_column(Threshold = thr)
}

gwas_results <- bind_rows(read_hits(sig_f, "sig"), read_hits(sug_f, "sug"))

out_cols <- c("lead_snp","is_imputed","rsID","Chr","Pos","PValue","SnpWeight","SnpWeightSE","EffectSize","Threshold","gene_name")
if (nrow(gwas_results) == 0) {
  # no hits — write empty, correctly-headed tables so downstream doesn't crash
  empty_full <- setNames(data.frame(matrix(ncol = length(out_cols), nrow = 0)), out_cols)
  write_tsv(empty_full, "full_annotation_covar.tsv")
  write_tsv(tibble(rsID=character(),Chr=integer(),Pos=integer(),PValue=double(),
                   SnpWeight=double(),SnpWeightSE=double(),EffectSize=double(),Threshold=character()),
            "imputed_snps_no_lead_covar.tsv")
  message("No sig/sug hits — wrote empty annotation tables."); quit(save = "no")
}

axiom_anno_df <- read_csv(paste0(axiom_anno, "Axiom_Pk_mal.na36.r1.a1.annot.csv"), comment = "#", show_col_types = FALSE) %>%
  mutate(dbsnp    = na_if(`dbSNP RS ID`, "---"),
         extended = na_if(`Extended RSID`, "---"),
         cust     = na_if(`cust_rsid`, "---"),
         rsid_final = coalesce(dbsnp, extended, cust)) %>%
  filter(!is.na(rsid_final)) %>%
  distinct(rsid_final, .keep_all = TRUE)

gwas_results_annotated <- gwas_results %>%
  left_join(axiom_anno_df, by = c("rsID" = "rsid_final")) %>%
  arrange(Chr, Pos)

lead_snp_df <- gwas_results_annotated %>% mutate(is_imputed = !str_detect(rsID, "^rs"))

non_imputed_snps <- lead_snp_df %>% filter(!is_imputed) %>% select(Chr, Pos)
lead_status <- lead_snp_df %>% filter(is_imputed) %>% rowwise() %>%
  mutate(lead_snp = if_else(any(abs(non_imputed_snps$Pos - Pos) <= 50000 & non_imputed_snps$Chr == Chr),
                            "Yes", "No")) %>% ungroup() %>% select(rsID, lead_snp)

lead_snp_df <- lead_snp_df %>% left_join(lead_status, by = "rsID") %>%
  mutate(lead_snp = if_else(is.na(lead_snp), "Yes", lead_snp))

lead_snp_df %>% relocate(lead_snp, is_imputed) %>% write_tsv("full_annotation_covar.tsv")

lead_snp_df %>% filter(is_imputed & lead_snp == "No") %>%
  select(rsID, Chr, Pos, PValue, SnpWeight, SnpWeightSE, EffectSize, Threshold) %>%
  arrange(Chr, Pos) %>%
  mutate(new_signal = c(TRUE, diff(Pos) > 50000 | diff(Chr) != 0), signal_id = cumsum(new_signal)) %>%
  select(-new_signal) %>% write_tsv("imputed_snps_no_lead_covar.tsv")

message("Annotated: full_annotation_covar.tsv (", nrow(lead_snp_df), " rows)")
