#!/usr/bin/env Rscript
# annotate_warped.R
# Standalone position-based annotation for warpedLMM outputs (the annotation
# block of imputation_1000G_warpedLMM.Rmd, extracted so it runs in one line).
# Auto-discovers every *_out dir under BASE_DIR that holds
# sig_snps_*_K0_ld.txt / sug_snps_*_K0_ld.txt, maps Chr:Pos to the Axiom
# annotation gene, and writes full_annotation.tsv (+ imputed_snps_no_lead.tsv)
# into each — same column format as the main scan so downstream joins line up.
#
#   cd $WARP_BASE/idc && Rscript annotate_warped.R        # annotate every outcome here
#   Rscript annotate_warped.R /path/to/base_dir           # or point it at a base dir
#
# Columns: lead_snp is_imputed Chr ChrPos Dist PValue Beta SE warped Threshold Pos gene_name rsID label

suppressMessages(library(tidyverse))

args       <- commandArgs(trailingOnly = TRUE)
BASE_DIR   <- if (length(args) >= 1) args[[1]] else getwd()
AXIOM_ANNO <- "/g/data/pq84/malaria/Parasite_and_human_genetic_risk_factors_for_Pk_malaria/human_genomics/axiom_array/data/axiom_lib_data/Axiom_Pk_mal.na36.r1.a1.annot.csv"

extract_gene_name <- function(assoc_gene) {
  if (is.na(assoc_gene) || assoc_gene == "---") return(NA_character_)
  for (entry in str_split(assoc_gene, " /// ")[[1]]) {
    parts <- str_split(str_trim(entry), " // ")[[1]]
    if (length(parts) >= 5 && str_trim(parts[5]) != "---" && str_trim(parts[5]) != "")
      return(str_trim(parts[5]))
  }
  NA_character_
}

axiom_anno_df <- read_csv(AXIOM_ANNO, comment = "#", show_col_types = FALSE) %>%
  mutate(Chromosome = suppressWarnings(as.numeric(Chromosome)),
         Pos        = suppressWarnings(as.numeric(`Physical Position`)),
         gene_name  = map_chr(`Associated Gene`, extract_gene_name)) %>%
  filter(!is.na(Chromosome), !is.na(Pos)) %>%
  distinct(Chromosome, Pos, .keep_all = TRUE) %>%
  select(Chromosome, Pos, gene_name)

out_dirs <- list.dirs(BASE_DIR, recursive = TRUE, full.names = TRUE)
out_dirs <- out_dirs[grepl("_out$", out_dirs)]
out_dirs <- out_dirs[vapply(out_dirs, function(d)
  length(list.files(d, pattern = "^s(ig|ug)_snps_.*_K0_ld\\.txt$")) > 0, logical(1))]
if (length(out_dirs) == 0) stop("No *_out dirs with sig/sug snp files under ", BASE_DIR)

for (d in out_dirs) {
  sig_file <- list.files(d, pattern = "^sig_snps_.*_K0_ld\\.txt$", full.names = TRUE)
  sug_file <- list.files(d, pattern = "^sug_snps_.*_K0_ld\\.txt$", full.names = TRUE)
  sig_df <- if (length(sig_file)) read_tsv(sig_file[1], show_col_types = FALSE) %>% mutate(Threshold = "sig") else tibble()
  sug_df <- if (length(sug_file)) read_tsv(sug_file[1], show_col_types = FALSE) %>% mutate(Threshold = "sug") else tibble()

  gwas_results <- bind_rows(sig_df, sug_df) %>%
    mutate(Chr = suppressWarnings(as.numeric(Chr)),
           Pos = suppressWarnings(as.numeric(ChrPos))) %>%
    filter(!is.na(Chr), !is.na(Pos))
  if (nrow(gwas_results) == 0) { message("empty (0 hits): ", basename(d)); next }

  ann <- gwas_results %>%
    left_join(axiom_anno_df, by = c("Chr" = "Chromosome", "Pos" = "Pos")) %>%
    mutate(rsID       = paste0("chr", as.integer(Chr), ":", as.integer(Pos)),
           label      = coalesce(gene_name, rsID),
           is_imputed = is.na(gene_name)) %>%
    arrange(Chr, Pos)

  lead_status <- ann %>% filter(is_imputed) %>% rowwise() %>%
    mutate(lead_snp = if_else(any(axiom_anno_df$Chromosome == Chr &
                                  abs(axiom_anno_df$Pos - Pos) <= 50000), "Yes", "No")) %>%
    ungroup() %>% select(rsID, lead_snp)

  out <- ann %>% left_join(lead_status, by = "rsID") %>%
    mutate(lead_snp = if_else(is.na(lead_snp), "Yes", lead_snp)) %>%
    relocate(lead_snp, is_imputed)

  write_tsv(out, file.path(d, "full_annotation.tsv"))
  out %>% filter(is_imputed & lead_snp == "No") %>%
    select(rsID, Chr, Pos, PValue, Beta, SE, warped, Threshold) %>% arrange(Chr, Pos) %>%
    write_tsv(file.path(d, "imputed_snps_no_lead.tsv"))
  message("annotated: ", basename(d), "  (", nrow(out), " rows)")
}
