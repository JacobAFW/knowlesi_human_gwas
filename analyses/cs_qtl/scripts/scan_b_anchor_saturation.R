#!/usr/bin/env Rscript
#
# cs-QTL Scan B anchor saturation diagnostic
# ------------------------------------------
# Distribution of host hits per parasite anchor — distinguishes between two
# competing hypotheses for Scan B's high sig-hit count (1,359 raw → 259 clumped):
#
#   (H1) "Polygenic biology": each parasite anchor genuinely interacts with
#        many independent host loci. Expectation: concentrated distribution
#        — a few anchors carry most hits; strong correlation between anchor's
#        top-host-hit p-value and hit count (true loci have stronger signal +
#        more LD-blocks of hits surrounding them).
#
#   (H2) "Diffuse residual confounding": parasite anchors with population-
#        structure overlap pick up host SNPs broadly. Expectation: evenly
#        spread distribution — most anchors have similar hit counts; weak
#        correlation between strength and hit count.
#
# Inputs:
#   results/parasite_anchored_sig_clumped_leads.tsv
#
# Outputs:
#   scan_b_anchor_saturation.tsv     — per-anchor stats
#   scan_b_anchor_saturation.txt     — methods-note summary

suppressPackageStartupMessages({
  library(tidyverse)
})

N_PERM <- 10000
SEED   <- 20260526
set.seed(SEED)

# ---- Paths -----------------------------------------------------------------
get_script_dir <- function() {
  args <- commandArgs(trailingOnly = FALSE)
  file_arg <- sub("^--file=", "", grep("^--file=", args, value = TRUE))
  if (length(file_arg) > 0) return(normalizePath(dirname(file_arg)))
  if (!is.null(sys.frame(1)$ofile)) return(normalizePath(dirname(sys.frame(1)$ofile)))
  normalizePath(".")
}
script_dir   <- get_script_dir()
CSQTL_V2_DIR <- normalizePath(file.path(script_dir, ".."))
RESULTS_DIR  <- file.path(CSQTL_V2_DIR, "results")

scan_b_file  <- file.path(RESULTS_DIR, "parasite_anchored_sig_clumped_leads.tsv")
out_tsv      <- file.path(CSQTL_V2_DIR, "scan_b_anchor_saturation.tsv")
out_txt      <- file.path(CSQTL_V2_DIR, "scan_b_anchor_saturation.txt")

stopifnot(file.exists(scan_b_file))

# ---- Load + parse ----------------------------------------------------------
scan_b <- read_tsv(scan_b_file, show_col_types = FALSE)

sb_match <- str_match(scan_b$anchor, "ordered_PKNH_(\\d+)_v2_(\\d+)")
scan_b <- scan_b %>%
  mutate(
    parasite_chr = as.integer(sb_match[, 2]),
    parasite_pos = as.integer(sb_match[, 3])
  )

# ---- Per-anchor saturation -------------------------------------------------
anchor_stats <- scan_b %>%
  group_by(anchor, parasite_chr, parasite_pos) %>%
  summarise(
    n_host_hits           = n(),
    n_unique_host_chrs    = n_distinct(Chr),
    best_host_p           = min(PValue, na.rm = TRUE),
    best_host_snp         = SNP[which.min(PValue)],
    n_passing_scan_wide   = sum(passes_scan_wide, na.rm = TRUE),
    .groups = "drop"
  ) %>%
  arrange(desc(n_host_hits))

# ---- Concentration metrics -------------------------------------------------
total_hits     <- sum(anchor_stats$n_host_hits)
n_anchors      <- nrow(anchor_stats)
top_n_share <- function(n) {
  sum(anchor_stats$n_host_hits[seq_len(min(n, n_anchors))]) / total_hits
}

# Gini coefficient — 0 = perfectly even, 1 = one anchor takes all
hits_sorted <- sort(anchor_stats$n_host_hits)
n           <- length(hits_sorted)
gini <- if (n > 1) {
  ( 2 * sum(seq_len(n) * hits_sorted) - (n + 1) * sum(hits_sorted) ) / (n * sum(hits_sorted))
} else NA_real_

# ---- Strength × hit-count correlation --------------------------------------
# Spearman between -log10(best_host_p) and n_host_hits
# Under H1 (polygenic biology), strong anchors carry more hits.
# Under H2 (confounding), no strong relationship expected.
cor_test <- cor.test(
  -log10(anchor_stats$best_host_p),
  anchor_stats$n_host_hits,
  method = "spearman", exact = FALSE
)

# ---- Permutation null for the Spearman correlation ------------------------
# Parametric Spearman p assumes a specific null distribution that can be
# misspecified for small N or non-iid data. The honest test is a label-shuffle
# permutation: scramble the (best_host_p ↔ n_host_hits) pairing across anchors,
# recompute ρ, repeat N_PERM times. Empirical p = fraction with |ρ| ≥ observed.
obs_rho <- cor_test$estimate

perm_rho <- numeric(N_PERM)
strength <- -log10(anchor_stats$best_host_p)
hits     <- anchor_stats$n_host_hits

for (i in seq_len(N_PERM)) {
  perm_rho[i] <- cor(strength, sample(hits), method = "spearman")
}

perm_p_two_sided <- (sum(abs(perm_rho) >= abs(obs_rho)) + 1) / (N_PERM + 1)
perm_p_one_sided <- (sum(perm_rho >= obs_rho) + 1) / (N_PERM + 1)
perm_rho_q975    <- quantile(perm_rho, 0.975, names = FALSE)

# ---- Build summary ---------------------------------------------------------
summary_lines <- c(
  "# Scan B anchor saturation diagnostic",
  sprintf("# Generated: %s", format(Sys.time(), "%Y-%m-%d %H:%M %Z")),
  "",
  sprintf("Parasite anchors with ≥1 sig host hit:  %d", n_anchors),
  sprintf("Total host hits (LD-clumped):           %d", total_hits),
  sprintf("Median host hits per anchor:            %.1f", median(anchor_stats$n_host_hits)),
  sprintf("Mean host hits per anchor:              %.1f", mean(anchor_stats$n_host_hits)),
  sprintf("Max host hits per anchor:               %d",  max(anchor_stats$n_host_hits)),
  sprintf("Median host chromosomes spanned/anchor: %.1f", median(anchor_stats$n_unique_host_chrs)),
  sprintf("Mean host chromosomes spanned/anchor:   %.1f", mean(anchor_stats$n_unique_host_chrs)),
  "",
  "## Concentration",
  sprintf("Top 5 anchors carry:    %.0f%% of all host hits", 100 * top_n_share(5)),
  sprintf("Top 10 anchors carry:   %.0f%% of all host hits", 100 * top_n_share(10)),
  sprintf("Top 20 anchors carry:   %.0f%% of all host hits", 100 * top_n_share(20)),
  sprintf("Gini coefficient:        %.3f  (0 = even, 1 = monopolistic)", gini),
  "",
  "## Strength × hit-count correlation",
  sprintf("Spearman ρ ( -log10(best_host_p) vs n_host_hits ):    %.3f", cor_test$estimate),
  sprintf("  Parametric p-value:                                %.3e", cor_test$p.value),
  sprintf("  Permutation p (one-sided, %d shuffles):           %.4f", N_PERM, perm_p_one_sided),
  sprintf("  Permutation p (two-sided):                         %.4f", perm_p_two_sided),
  sprintf("  97.5th percentile of null ρ:                       %.3f", perm_rho_q975),
  "",
  "Interpretation guide:",
  "  - Strong positive ρ (>0.5) + concentrated distribution (Gini > 0.5)",
  "    → consistent with polygenic biology (H1)",
  "  - Weak ρ (<0.2) + even distribution (Gini < 0.3)",
  "    → consistent with diffuse residual confounding (H2)",
  "  - Mixed / borderline → ambiguous, methods note + sensitivity needed",
  "",
  "## Top 15 anchors by host hit count"
)

top15 <- anchor_stats %>%
  slice_head(n = 15) %>%
  transmute(
    line = sprintf(
      "  chr%02d:%d  hits=%d  chrs=%d  best_p=%.2e  sw_pass=%d  top_host=%s",
      parasite_chr, parasite_pos,
      n_host_hits, n_unique_host_chrs,
      best_host_p, n_passing_scan_wide, best_host_snp
    )
  ) %>%
  pull(line)

summary_lines <- c(summary_lines, top15)

writeLines(summary_lines, out_txt)
cat(paste(summary_lines, collapse = "\n"), "\n")

# ---- Write -----------------------------------------------------------------
write_tsv(anchor_stats, out_tsv)
cat(sprintf("\nWrote per-anchor table:  %s\n", out_tsv))
cat(sprintf("Wrote summary:           %s\n", out_txt))
