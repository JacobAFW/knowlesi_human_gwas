#!/usr/bin/env Rscript
#
# cs-QTL cross-scan replication (bidirectional locus-level)
# ---------------------------------------------------------
# Joins the two scan-direction leads tables to identify (host_locus,
# parasite_locus) pairs that show up in BOTH scans (host-anchored AND
# parasite-anchored), with positional windows matched to the LD-clump
# windows used during anchor selection. Reciprocal locus-level hits are
# the strongest evidence of real cross-organism association.
#
# Matching logic (locus-level, both sides positional):
#   - Parasite-side: Scan A's parasite hit position (Chr, ChrPos)
#     within ±PARA_WINDOW_KB of Scan B's parasite anchor position
#     (parsed from the anchor ID `ordered_PKNH_<NN>_v2_<POS>_...`).
#   - Host-side: Scan A's host anchor position (looked up from
#     host_anchor_positions.tsv, produced in the Gadi Rmd §9b)
#     within ±HOST_WINDOW_KB of Scan B's host hit position (Chr, ChrPos).
#
# Window choices:
#   - PARA_WINDOW_KB = 100 — matches Scan B §5 --clump-kb (parasite scale).
#   - HOST_WINDOW_KB = 500 — matches Scan A §5 --clump-kb (host scale).
#
# Inputs:
#   results/host_anchored_sig_clumped_leads.tsv
#   results/parasite_anchored_sig_clumped_leads.tsv
#   results/host_anchor_positions.tsv     (from Gadi §9b)
#
# Outputs:
#   cross_scan_replication.tsv            — one row per replicated locus pair
#   cross_scan_replication_summary.txt    — methods-note summary

suppressPackageStartupMessages({
  library(tidyverse)
})

# ---- Tunables --------------------------------------------------------------
PARA_WINDOW_KB <- 100
HOST_WINDOW_KB <- 500
N_PERM         <- 10000           # permutation iterations for null
SEED           <- 20260526        # reproducibility
set.seed(SEED)

# ---- Paths -----------------------------------------------------------------
get_script_dir <- function() {
  args <- commandArgs(trailingOnly = FALSE)
  file_arg <- sub("^--file=", "", grep("^--file=", args, value = TRUE))
  if (length(file_arg) > 0) return(normalizePath(dirname(file_arg)))
  if (!is.null(sys.frame(1)$ofile)) {
    return(normalizePath(dirname(sys.frame(1)$ofile)))
  }
  normalizePath(".")
}
script_dir   <- get_script_dir()
CSQTL_V2_DIR <- normalizePath(file.path(script_dir, ".."))
RESULTS_DIR  <- file.path(CSQTL_V2_DIR, "results")

scan_a_file    <- file.path(RESULTS_DIR, "host_anchored_sig_clumped_leads.tsv")
scan_b_file    <- file.path(RESULTS_DIR, "parasite_anchored_sig_clumped_leads.tsv")
host_pos_file  <- file.path(RESULTS_DIR, "host_anchor_positions.tsv")
out_pairs_file <- file.path(CSQTL_V2_DIR, "cross_scan_replication.tsv")
out_sum_file   <- file.path(CSQTL_V2_DIR, "cross_scan_replication_summary.txt")

stopifnot("Scan A leads file missing"      = file.exists(scan_a_file))
stopifnot("Scan B leads file missing"      = file.exists(scan_b_file))
stopifnot("host_anchor_positions.tsv missing — produce via Gadi Rmd §9b first" =
          file.exists(host_pos_file))

# ---- Load ------------------------------------------------------------------
scan_a    <- read_tsv(scan_a_file,   show_col_types = FALSE)
scan_b    <- read_tsv(scan_b_file,   show_col_types = FALSE)
host_pos  <- read_tsv(host_pos_file, show_col_types = FALSE)

cat(sprintf("Scan A (host-anchored)     leads loaded: %d\n", nrow(scan_a)))
cat(sprintf("Scan B (parasite-anchored) leads loaded: %d\n", nrow(scan_b)))
cat(sprintf("Host anchor positions loaded:            %d\n", nrow(host_pos)))

# ---- Normalise IDs + positions --------------------------------------------

# Scan A: anchor = host SNP (rsID + _<counted>) ; SNP = parasite SNP (.bim format)
# Strip _<counted_allele> from anchor, join to host_anchor_positions for host genomic coords.
scan_a_norm <- scan_a %>%
  mutate(host_id = str_remove(anchor, "_[ACGT]$")) %>%
  left_join(
    host_pos %>%
      transmute(host_id = host_anchor,
                host_chr_a = as.integer(host_chr),
                host_bp_a  = as.integer(host_bp)),
    by = "host_id"
  ) %>%
  transmute(
    host_id,
    host_chr_a,
    host_bp_a,
    parasite_chr_a    = as.integer(Chr),
    parasite_bp_a     = as.integer(ChrPos),
    scan_a_parasite_snp = SNP,
    scan_a_p          = PValue,
    scan_a_beta       = SnpWeight,
    scan_a_passes_sw  = passes_scan_wide,
    scan_a_n_in_clump = n_in_clump
  )

stopifnot("Some Scan A host anchors failed to look up in host_anchor_positions.tsv" =
          !anyNA(scan_a_norm$host_chr_a) & !anyNA(scan_a_norm$host_bp_a))

# Scan B: anchor = parasite SNP (sanitised + _<counted>) ; SNP = host SNP (.bim format)
# Parse parasite chr+pos from anchor ID. Host chr+pos are already in (Chr, ChrPos).
sb_anchor_match <- str_match(scan_b$anchor, "ordered_PKNH_(\\d+)_v2_(\\d+)")
scan_b_norm <- scan_b %>%
  mutate(
    parasite_chr_b = as.integer(sb_anchor_match[, 2]),
    parasite_bp_b  = as.integer(sb_anchor_match[, 3]),
    host_chr_b     = as.integer(Chr),
    host_bp_b      = as.integer(ChrPos)
  ) %>%
  transmute(
    parasite_chr_b,
    parasite_bp_b,
    scan_b_parasite_anchor = anchor,
    host_chr_b,
    host_bp_b,
    scan_b_host_snp        = SNP,
    scan_b_p               = PValue,
    scan_b_beta            = SnpWeight,
    scan_b_passes_sw       = passes_scan_wide,
    scan_b_n_in_clump      = n_in_clump
  )

stopifnot("Scan B parasite-anchor parsing failed" =
          !anyNA(scan_b_norm$parasite_chr_b) & !anyNA(scan_b_norm$parasite_bp_b))
stopifnot("Scan B host-side position missing" =
          !anyNA(scan_b_norm$host_chr_b) & !anyNA(scan_b_norm$host_bp_b))

# ---- Bidirectional locus match --------------------------------------------
# Cartesian join on (host chr, parasite chr); filter by windows on both sides.
para_win_bp <- PARA_WINDOW_KB * 1000
host_win_bp <- HOST_WINDOW_KB * 1000

# Match function — reused for observed + permutations
match_pairs <- function(a_df, b_df,
                        para_window = para_win_bp, host_window = host_win_bp) {
  inner_join(
    a_df, b_df,
    by = c("host_chr_a"     = "host_chr_b",
           "parasite_chr_a" = "parasite_chr_b"),
    relationship = "many-to-many"
  ) %>%
  mutate(host_distance_bp     = abs(host_bp_a     - host_bp_b),
         parasite_distance_bp = abs(parasite_bp_a - parasite_bp_b)) %>%
  filter(host_distance_bp <= host_window,
         parasite_distance_bp <= para_window)
}

replicated <- match_pairs(scan_a_norm, scan_b_norm) %>%
  arrange(parasite_distance_bp + host_distance_bp / 5, scan_a_p) %>%
  mutate(
    replicated_per_anchor       = TRUE,
    replicated_scan_wide_both   = scan_a_passes_sw & scan_b_passes_sw,
    replicated_scan_wide_either = scan_a_passes_sw | scan_b_passes_sw
  )

# ---- Permutation null -----------------------------------------------------
# Question: how often does the observed count of reciprocal locus matches
# arise if Scan A's hit positions were random? Permute Scan A's parasite_bp
# AND host_bp within each row's chromosome; recount; compare.
#
# Chromosome span estimation: max observed position per chromosome across
# both scans (combined Scan A and Scan B). Conservative — slightly under-
# estimates true chromosome size, which makes the null slightly easier
# to beat, but the relative ordering of observed vs null is preserved.

parasite_chr_span <- bind_rows(
  scan_a_norm %>% select(chr = parasite_chr_a, bp = parasite_bp_a),
  scan_b_norm %>% select(chr = parasite_chr_b, bp = parasite_bp_b)
) %>%
  group_by(chr) %>%
  summarise(max_bp = max(bp, na.rm = TRUE), .groups = "drop")

host_chr_span <- bind_rows(
  scan_a_norm %>% select(chr = host_chr_a, bp = host_bp_a),
  scan_b_norm %>% select(chr = host_chr_b, bp = host_bp_b)
) %>%
  group_by(chr) %>%
  summarise(max_bp = max(bp, na.rm = TRUE), .groups = "drop")

# Lookup helpers
get_para_span <- function(chr) parasite_chr_span$max_bp[match(chr, parasite_chr_span$chr)]
get_host_span <- function(chr) host_chr_span$max_bp[match(chr, host_chr_span$chr)]

cat(sprintf("\nRunning %d permutations (this takes ~%ds at typical speeds)...\n",
            N_PERM, round(N_PERM / 1000)))

perm_counts <- integer(N_PERM)
n_a <- nrow(scan_a_norm)

for (i in seq_len(N_PERM)) {
  a_perm <- scan_a_norm %>%
    mutate(
      host_bp_a     = floor(runif(n_a) * get_host_span(host_chr_a)) + 1L,
      parasite_bp_a = floor(runif(n_a) * get_para_span(parasite_chr_a)) + 1L
    )
  perm_counts[i] <- nrow(match_pairs(a_perm, scan_b_norm))
}

obs_count   <- nrow(replicated)
perm_p      <- (sum(perm_counts >= obs_count) + 1) / (N_PERM + 1)   # one-sided empirical p
perm_mean   <- mean(perm_counts)
perm_median <- median(perm_counts)
perm_q95    <- quantile(perm_counts, 0.95, names = FALSE)

# ---- Summary --------------------------------------------------------------
summary_lines <- c(
  "# cs-QTL cross-scan replication (bidirectional locus-level)",
  sprintf("# Generated: %s", format(Sys.time(), "%Y-%m-%d %H:%M %Z")),
  sprintf("# Windows: parasite ± %d kb, host ± %d kb", PARA_WINDOW_KB, HOST_WINDOW_KB),
  sprintf("# Permutations: %d (seed %d)", N_PERM, SEED),
  "",
  sprintf("Scan A leads:                                %d", nrow(scan_a_norm)),
  sprintf("Scan B leads:                                %d", nrow(scan_b_norm)),
  "",
  "## Observed replication",
  sprintf("Reciprocal locus pairs (per-anchor sig both):   %d", obs_count),
  sprintf("  ...also scan-wide MTC on BOTH sides:          %d",
          sum(replicated$replicated_scan_wide_both,   na.rm = TRUE)),
  sprintf("  ...also scan-wide MTC on ≥1 side:             %d",
          sum(replicated$replicated_scan_wide_either, na.rm = TRUE)),
  sprintf("Unique host loci replicated:                    %d",
          n_distinct(paste(replicated$host_chr_a, replicated$host_bp_a))),
  sprintf("Unique parasite loci replicated:                %d",
          n_distinct(paste(replicated$parasite_chr_a, replicated$parasite_bp_a))),
  "",
  "## Permutation null (random position shuffle within chromosome)",
  sprintf("Mean reciprocal pairs under null:            %.2f", perm_mean),
  sprintf("Median reciprocal pairs under null:          %d",   perm_median),
  sprintf("95th percentile under null:                  %.0f", perm_q95),
  sprintf("Empirical one-sided p-value:                 %.4f", perm_p),
  sprintf("Enrichment over mean null:                   %.1fx", obs_count / max(perm_mean, 1e-9)),
  "",
  "## Top 10 reciprocal pairs (by Scan A p-value)"
)

top10 <- replicated %>%
  slice_min(scan_a_p, n = 10) %>%
  transmute(
    line = sprintf(
      "  %-15s  host chr%-2d:%d  ↔  parasite chr%-2d:%d  (%s away, p_A=%.1e, p_B=%.1e, sw_both=%s)",
      host_id, host_chr_a, host_bp_a,
      parasite_chr_a, parasite_bp_a,
      paste0(round(host_distance_bp / 1000), "kb host / ",
             round(parasite_distance_bp / 1000), "kb parasite"),
      scan_a_p, scan_b_p, replicated_scan_wide_both
    )
  ) %>%
  pull(line)

summary_lines <- c(summary_lines, top10)
writeLines(summary_lines, out_sum_file)
cat(paste(summary_lines, collapse = "\n"), "\n")

# ---- Write replicated pairs table -----------------------------------------
write_tsv(replicated, out_pairs_file)
cat(sprintf("\nWrote pairs table:  %s\n", out_pairs_file))
cat(sprintf("Wrote summary:      %s\n", out_sum_file))
