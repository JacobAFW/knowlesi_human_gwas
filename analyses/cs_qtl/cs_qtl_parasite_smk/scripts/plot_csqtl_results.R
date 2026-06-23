#!/usr/bin/env Rscript
# cs-QTL plotting: per-anchor Manhattan, QQ, lambda, and sig/suggestive hit
# lists. Adapted from `eqtl_smk/scripts/plot_fastlmm_results.R`. cs-QTL is
# always trans (test_snps and phenotype are from different organisms), so
# the cis-window logic is dropped entirely.
#
# Inputs (positional):
#   1. <result_tsv>  per-anchor fastLMM result file
#
# Outputs (in the same directory as the input result):
#   - sig_snps_<anchor>.txt          always written (may be empty)
#   - suggestive_snps_<anchor>.txt   always written (may be empty)
#   - lambda_<anchor>.txt            always written (per-anchor diagnostic)
#   - manhattan_<anchor>.png         only if any sig hit (Bonferroni 0.05/n)
#   - qq_<anchor>.png                only if any sig hit

suppressPackageStartupMessages({
  library(tidyverse)
  library(data.table)
  library(scales)
  library(QCEWAS)
  library(ggExtra)
})

args <- commandArgs(trailingOnly = TRUE)
if (length(args) < 1) stop("Usage: Rscript plot_csqtl_results.R <result_tsv>")

file_path <- args[1]
anchor_id <- str_remove(basename(file_path), "\\.tsv$") %>% str_trim() %>% str_squish()
outdir    <- dirname(file_path)

# Load cs-QTL results
gwasResults <- read_tsv(file_path, show_col_types = FALSE) %>%
  mutate(Chr = as.factor(Chr), SNP = as.factor(SNP))

n_snps <- nrow(gwasResults)
if (n_snps == 0) {
  message("No rows in result file; writing empty hit lists only.")
  write_tsv(tibble(), file.path(outdir, paste0("sig_snps_",        anchor_id, ".txt")))
  write_tsv(tibble(), file.path(outdir, paste0("suggestive_snps_", anchor_id, ".txt")))
  quit(status = 0)
}

p_cutoff          <- 0.05 / n_snps
suggestive_cutoff <- min(1 / n_snps, 0.05)


# ---- Manhattan ---------------------------------------------------------------
my_manhattan <- function(df, p_cut, sug_cut) {
  df %>%
    mutate(Chr = as.factor(as.numeric(as.character(Chr)))) %>%
    arrange(Chr, ChrPos) %>%
    mutate(SNP  = row_number(),
           logP = -log10(PValue),
           size = ifelse(logP > -log10(p_cut),
                         rescale(logP, to = c(1.5, 5)),
                         1)) -> gwas
  chr_labels <- gwas %>% group_by(Chr) %>%
    summarise(center = mean(SNP), .groups = "drop")
  ggplot(gwas, aes(x = SNP, y = logP, colour = Chr, size = size)) +
    geom_point() +
    geom_hline(yintercept = -log10(p_cut),   linetype = 2) +
    geom_hline(yintercept = -log10(sug_cut), linetype = "dotted") +
    scale_colour_viridis_d() +
    scale_size_identity() +
    scale_x_continuous(breaks = chr_labels$center, labels = chr_labels$Chr) +
    labs(x = "Chromosome", y = expression(-log[10]("P-value"))) +
    theme(axis.title    = element_text(size = 16),
          axis.text     = element_text(size = 14),
          legend.position = "none")
}


# ---- QQ ----------------------------------------------------------------------
my_qq_plot <- function(df) {
  pvector <- df %>% filter(PValue > 0 & PValue < 1 & !is.na(PValue)) %>% pull(PValue)
  if (length(pvector) < 2) return(ggplot() + theme_void())
  o   <- -log10(sort(pvector))
  e   <- -log10(ppoints(length(pvector)))
  tmp <- data.frame(e = e, o = o)
  ggMarginal(
    ggplot(tmp, aes(e, o)) +
      geom_point(colour = "#1F968BFF") +
      geom_abline(colour = "#440154FF") +
      xlab(expression(Expected ~ -log[10](italic(p)))) +
      ylab(expression(Observed ~ -log[10](italic(p)))) +
      theme(axis.title = element_text(size = 16),
            axis.text  = element_text(size = 14)),
    type = "histogram", bins = 50
  )
}


# ---- Lambda (genomic inflation) ----------------------------------------------
my_lambda <- function(df) {
  df %>% select(PValue) %>% drop_na() %>% pull() %>% P_lambda()
}


# ---- Hit lists ---------------------------------------------------------------
sig_hits <- gwasResults %>% filter(PValue < p_cutoff)
sug_hits <- gwasResults %>% filter(PValue < 0.05, PValue < suggestive_cutoff)
has_hits <- any(gwasResults$PValue < p_cutoff)


# ---- Write outputs -----------------------------------------------------------
manhattan_fp <- file.path(outdir, paste0("manhattan_",      anchor_id, ".png"))
qq_fp        <- file.path(outdir, paste0("qq_",             anchor_id, ".png"))
lambda_fp    <- file.path(outdir, paste0("lambda_",         anchor_id, ".txt"))
sig_fp       <- file.path(outdir, paste0("sig_snps_",       anchor_id, ".txt"))
sug_fp       <- file.path(outdir, paste0("suggestive_snps_", anchor_id, ".txt"))

# Lambda is always written — it's the per-anchor calibration diagnostic.
write.table(my_lambda(gwasResults), lambda_fp,
            col.names = FALSE, row.names = FALSE,
            sep = "\t", quote = FALSE)

if (has_hits) {
  ggsave(manhattan_fp, my_manhattan(gwasResults, p_cutoff, suggestive_cutoff),
         dpi = 300, width = 20)
  ggsave(qq_fp, my_qq_plot(gwasResults), dpi = 300)
}

write_tsv(sig_hits, sig_fp)
write_tsv(sug_hits, sug_fp)
