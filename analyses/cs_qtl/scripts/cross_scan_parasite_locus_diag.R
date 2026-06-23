#!/usr/bin/env Rscript
#
# cs-QTL cross-scan PARASITE-LOCUS diagnostic
# -------------------------------------------
# This is the half-replication check: do the two scans converge on the same
# parasite genomic regions, regardless of which host SNPs they invoke?
#
# It answers: "For each Scan A hit (host_anchor H → parasite SNP P), is there
# a Scan B anchor near P on the parasite genome?" Window = ±100 kb (matches
# the parasite-side LD-clump --clump-kb used in Scan B §5 anchor selection).
#
# This is NOT the full reciprocal replication — for that we need host
# positions for the Scan A anchors (produced separately on Gadi, then layered
# in by cross_scan_replication.R once `host_anchor_positions.tsv` lands here).
# But it's the parasite half, runnable on local data alone, and it tells us
# whether the chr14 hotspot signal converges across the two scan directions.
#
# Inputs:
#   results/host_anchored_sig_clumped_leads.tsv
#   results/parasite_anchored_sig_clumped_leads.tsv
#
# Output:
#   cross_scan_parasite_locus_diag.tsv  (one row per (Scan A hit, nearby Scan B anchor) pair)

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

scan_a_file <- file.path(RESULTS_DIR, "host_anchored_sig_clumped_leads.tsv")
scan_b_file <- file.path(RESULTS_DIR, "parasite_anchored_sig_clumped_leads.tsv")
out_file    <- file.path(CSQTL_V2_DIR, "cross_scan_parasite_locus_diag.tsv")

WINDOW_KB <- 100   # ±100 kb parasite window, matches Scan B §5 --clump-kb

stopifnot(file.exists(scan_a_file), file.exists(scan_b_file))

# ---- Load + normalise -----------------------------------------------------
scan_a <- read_tsv(scan_a_file, show_col_types = FALSE)
scan_b <- read_tsv(scan_b_file, show_col_types = FALSE)

# Scan A: parasite hit position is in (Chr, ChrPos)
scan_a_norm <- scan_a %>%
  transmute(
    host_anchor       = str_remove(anchor, "_[ACGT]$"),
    scan_a_anchor_raw = anchor,
    parasite_chr      = as.integer(Chr),
    parasite_pos      = as.integer(ChrPos),
    scan_a_parasite_snp = SNP,
    scan_a_p          = PValue,
    scan_a_beta       = SnpWeight,
    scan_a_passes_sw  = passes_scan_wide
  )

# Scan B: parasite anchor position is parsed from the anchor ID
sb_match <- str_match(scan_b$anchor, "ordered_PKNH_(\\d+)_v2_(\\d+)")
scan_b_norm <- scan_b %>%
  mutate(
    parasite_chr_b   = as.integer(sb_match[, 2]),
    parasite_pos_b   = as.integer(sb_match[, 3]),
    scan_b_anchor_id = anchor,
    scan_b_host_snp  = SNP,
    scan_b_p         = PValue,
    scan_b_beta      = SnpWeight,
    scan_b_passes_sw = passes_scan_wide
  ) %>%
  select(parasite_chr_b, parasite_pos_b, scan_b_anchor_id, scan_b_host_snp,
         scan_b_p, scan_b_beta, scan_b_passes_sw)

stopifnot("Scan B parasite-anchor parse failed" =
          !anyNA(scan_b_norm$parasite_chr_b) & !anyNA(scan_b_norm$parasite_pos_b))

# Collapse Scan B leads to unique parasite-anchor positions (a single anchor can
# appear in many rows — once per host SNP it associated with). For the parasite-
# locus diagnostic we want one entry per Scan B anchor with its strongest p-value.
scan_b_anchors <- scan_b_norm %>%
  group_by(parasite_chr_b, parasite_pos_b, scan_b_anchor_id) %>%
  summarise(
    scan_b_p_best        = min(scan_b_p,   na.rm = TRUE),
    scan_b_n_host_hits   = n(),
    scan_b_any_passes_sw = any(scan_b_passes_sw, na.rm = TRUE),
    .groups = "drop"
  )

cat(sprintf("Scan A hits        : %d\n", nrow(scan_a_norm)))
cat(sprintf("Scan B unique anchors: %d  (across %d host-side hit rows)\n",
            nrow(scan_b_anchors), nrow(scan_b_norm)))

# ---- Window-match: Scan A hits to Scan B anchors --------------------------
# Cartesian join, filter by chr + window
window_bp <- WINDOW_KB * 1000

co_locus <- scan_a_norm %>%
  inner_join(scan_b_anchors,
             by = c("parasite_chr" = "parasite_chr_b"),
             relationship = "many-to-many") %>%
  mutate(distance_bp = abs(parasite_pos - parasite_pos_b)) %>%
  filter(distance_bp <= window_bp) %>%
  arrange(parasite_chr, parasite_pos, distance_bp) %>%
  select(host_anchor, parasite_chr, scan_a_parasite_snp, parasite_pos,
         scan_b_anchor_id, parasite_pos_b, distance_bp,
         scan_a_p, scan_b_p_best,
         scan_a_passes_sw, scan_b_any_passes_sw,
         scan_a_beta, scan_b_n_host_hits)

# ---- Summary --------------------------------------------------------------
n_scan_a_with_match <- co_locus %>% distinct(host_anchor, parasite_chr, parasite_pos) %>% nrow()
n_scan_b_with_match <- co_locus %>% distinct(scan_b_anchor_id) %>% nrow()

cat("\n--- Parasite-locus co-occurrence summary ---\n")
cat(sprintf("Window: ±%d kb on parasite genome\n", WINDOW_KB))
cat(sprintf("Scan A hits with ≥1 nearby Scan B anchor: %d / %d\n",
            n_scan_a_with_match, nrow(scan_a_norm)))
cat(sprintf("Scan B anchors with ≥1 nearby Scan A hit: %d / %d\n",
            n_scan_b_with_match, nrow(scan_b_anchors)))
cat(sprintf("Total co-locus pairs found:               %d\n", nrow(co_locus)))

# Per-chromosome breakdown
cat("\nCo-occurrence by parasite chromosome:\n")
co_locus %>%
  count(parasite_chr, name = "n_pairs") %>%
  arrange(desc(n_pairs)) %>%
  print()

cat("\nTop 15 closest (Scan A hit, Scan B anchor) co-locus pairs:\n")
co_locus %>%
  arrange(distance_bp, scan_a_p) %>%
  slice_head(n = 15) %>%
  transmute(
    parasite_locus = sprintf("chr%02d:%d (Scan A) ↔ chr%02d:%d (Scan B)",
                             parasite_chr, parasite_pos,
                             parasite_chr, parasite_pos_b),
    distance_kb    = sprintf("%.1f", distance_bp / 1000),
    host_anchor,
    scan_a_p       = sprintf("%.2e", scan_a_p),
    scan_b_p_best  = sprintf("%.2e", scan_b_p_best),
    sw_both        = scan_a_passes_sw & scan_b_any_passes_sw
  ) %>%
  print(n = 15, width = Inf)

# Chr14 spotlight — the candidate cross-scan hotspot
cat("\nchr14 spotlight (the parasite hotspot candidate):\n")
co_locus %>%
  filter(parasite_chr == 14) %>%
  arrange(distance_bp, scan_a_p) %>%
  transmute(
    host_anchor,
    scan_a_snp       = scan_a_parasite_snp,
    scan_a_pos       = parasite_pos,
    scan_b_anchor    = scan_b_anchor_id,
    scan_b_pos       = parasite_pos_b,
    distance_kb      = sprintf("%.1f", distance_bp / 1000),
    scan_a_p         = sprintf("%.2e", scan_a_p),
    scan_b_p_best    = sprintf("%.2e", scan_b_p_best)
  ) %>%
  print(n = Inf, width = Inf)

# ---- Permutation null -----------------------------------------------------
# Question: how often does the observed count of parasite-locus co-occurrence
# arise if Scan A's parasite hit positions were random within their actual
# chromosomes? Preserves per-chromosome hit density, randomises positions.

parasite_chr_span <- bind_rows(
  scan_a_norm %>% select(chr = parasite_chr,    bp = parasite_pos),
  scan_b_anchors %>% select(chr = parasite_chr_b, bp = parasite_pos_b)
) %>%
  group_by(chr) %>%
  summarise(max_bp = max(bp, na.rm = TRUE), .groups = "drop")

get_para_span <- function(chr) {
  parasite_chr_span$max_bp[match(chr, parasite_chr_span$chr)]
}

cat(sprintf("\nRunning %d permutations...\n", N_PERM))

perm_counts <- integer(N_PERM)
n_a <- nrow(scan_a_norm)

for (i in seq_len(N_PERM)) {
  a_perm <- scan_a_norm %>%
    mutate(parasite_pos = floor(runif(n_a) * get_para_span(parasite_chr)) + 1L)
  perm_counts[i] <- a_perm %>%
    inner_join(scan_b_anchors,
               by = c("parasite_chr" = "parasite_chr_b"),
               relationship = "many-to-many") %>%
    filter(abs(parasite_pos - parasite_pos_b) <= window_bp) %>%
    nrow()
}

obs_count   <- nrow(co_locus)
perm_p      <- (sum(perm_counts >= obs_count) + 1) / (N_PERM + 1)
perm_mean   <- mean(perm_counts)
perm_median <- median(perm_counts)
perm_q95    <- quantile(perm_counts, 0.95, names = FALSE)

cat("\n--- Permutation null for parasite-locus co-occurrence ---\n")
cat(sprintf("Observed pairs:                  %d\n", obs_count))
cat(sprintf("Mean pairs under null:           %.2f\n", perm_mean))
cat(sprintf("Median pairs under null:         %d\n",   perm_median))
cat(sprintf("95th percentile under null:      %.0f\n", perm_q95))
cat(sprintf("Empirical one-sided p-value:     %.4f\n", perm_p))
cat(sprintf("Enrichment over mean null:       %.1fx\n", obs_count / max(perm_mean, 1e-9)))

# ---- Write ----------------------------------------------------------------
write_tsv(co_locus, out_file)
cat(sprintf("\nWrote: %s\n", out_file))
