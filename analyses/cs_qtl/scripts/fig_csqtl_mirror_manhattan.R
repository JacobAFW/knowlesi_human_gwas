#!/usr/bin/env Rscript
#
# Figure: cs-QTL mirror Manhattan (Option A)
# -------------------------------------------
# Two-panel mirror layout inspired by Band et al. 2022 Fig 1a/b:
#   - Top half: parasite genome (positive y-axis) — points are parasite SNPs
#     appearing as either Scan A hits or Scan B anchors, plotted at their
#     parasite chr:pos with -log10(scan p-value).
#   - Bottom half: host genome (negative y-axis) — points are host SNPs
#     appearing as either Scan A anchors or Scan B hits, plotted at their
#     host chr:pos with -log10(p) drawn downward.
#
# Each point is coloured by scan direction:
#   - Scan A (host-anchored): #414487 (viridis deep purple — "Male" in V2 Fig 1)
#   - Scan B (parasite-anchored): #22a884 (viridis green — "Severe" in V2 Fig 1)
# Scan-wide-significant hits are emphasised in #d44842 (inferno red —
# "Non-severe" in V2 Fig 1) and labelled with their gene name where annotated.
#
# Outputs: figures/csqtl_mirror_manhattan.{png,svg,pdf}
#
# Run from local Mac (Rscript scripts/fig_csqtl_mirror_manhattan.R).
# Requires: tidyverse, ggrepel, scales, patchwork (optional).

suppressPackageStartupMessages({
  library(tidyverse)
  library(ggrepel)
  library(scales)
})

# ---- Paths -----------------------------------------------------------------
BASE_DIR    <- "/Users/jacobwestaway/Desktop/Menzies/Publications/Human_GWAS/drafts/cs_qtl_v2"
RESULTS_DIR <- file.path(BASE_DIR, "results")
FIG_DIR     <- file.path(BASE_DIR, "figures")
dir.create(FIG_DIR, showWarnings = FALSE, recursive = TRUE)

# Palette — match V2 Fig 1 exactly
COL_SCAN_A    <- "#414487"  # viridis deep purple
COL_SCAN_B    <- "#22a884"  # viridis green
COL_SW_HIGHLIGHT <- "#d44842"  # inferno red
COL_CHR_ALT   <- c("#414487", "#7e7ba8")  # alternating chr bands (Scan A side)
COL_CHR_ALT_B <- c("#22a884", "#7dc7b2")  # alternating chr bands (Scan B side)

# Common ggplot theme
theme_csqtl <- function(base_size = 12) {
  theme_minimal(base_size = base_size) +
    theme(
      panel.grid.minor = element_blank(),
      panel.grid.major.x = element_blank(),
      panel.grid.major.y = element_line(color = "grey92"),
      axis.line = element_line(color = "grey50"),
      legend.position = "top",
      legend.title = element_blank(),
      strip.text = element_text(face = "bold"),
      plot.title = element_text(face = "bold")
    )
}


# ---- Load + normalise ------------------------------------------------------
scan_a <- read_tsv(file.path(RESULTS_DIR, "host_anchored_sig_clumped_leads_annotated.tsv"),
                   show_col_types = FALSE)
scan_b <- read_tsv(file.path(RESULTS_DIR, "parasite_anchored_sig_clumped_leads_annotated.tsv"),
                   show_col_types = FALSE)
host_pos <- read_tsv(file.path(RESULTS_DIR, "host_anchor_positions.tsv"),
                     show_col_types = FALSE)

# Build the parasite-axis points (TOP HALF):
# - Scan A: parasite hit positions (one point per Scan A row)
# - Scan B: parasite anchor positions (parsed from anchor ID, one per anchor)
sb_match <- str_match(scan_b$anchor, "ordered_PKNH_(\\d+)_v2_(\\d+)")
scan_b <- scan_b %>%
  mutate(parasite_chr = as.integer(sb_match[, 2]),
         parasite_bp  = as.integer(sb_match[, 3]))

parasite_pts <- bind_rows(
  scan_a %>%
    transmute(chr = as.integer(Chr), bp = as.integer(ChrPos),
              p = PValue, scan = "Scan A (host-anchored)",
              passes_sw = passes_scan_wide,
              label_gene = parasite_hit_gene,
              host_partner = host_anchor_gene),
  scan_b %>%
    distinct(parasite_chr, parasite_bp, parasite_anchor_gene,
             passes_scan_wide, PValue) %>%   # one row per anchor (best p)
    group_by(parasite_chr, parasite_bp, parasite_anchor_gene) %>%
    summarise(p = min(PValue), passes_sw = any(passes_scan_wide),
              .groups = "drop") %>%
    transmute(chr = parasite_chr, bp = parasite_bp, p = p,
              scan = "Scan B (parasite-anchored)",
              passes_sw = passes_sw,
              label_gene = parasite_anchor_gene,
              host_partner = NA_character_)
)

# Build the host-axis points (BOTTOM HALF):
# - Scan A: host anchor positions (from host_anchor_positions.tsv)
# - Scan B: host hit positions (Chr/ChrPos in scan_b are host coords)
host_pts <- bind_rows(
  scan_a %>%
    transmute(host_id = host_anchor_id, p = PValue,
              scan = "Scan A (host-anchored)",
              passes_sw = passes_scan_wide,
              label_gene = host_anchor_gene,
              parasite_partner = parasite_hit_gene) %>%
    left_join(host_pos %>% select(host_anchor, host_chr, host_bp),
              by = c("host_id" = "host_anchor")) %>%
    transmute(chr = as.integer(host_chr), bp = as.integer(host_bp),
              p, scan, passes_sw, label_gene, parasite_partner),
  scan_b %>%
    transmute(chr = as.integer(Chr), bp = as.integer(ChrPos),
              p = PValue, scan = "Scan B (parasite-anchored)",
              passes_sw = passes_scan_wide,
              label_gene = host_hit_gene,
              parasite_partner = parasite_anchor_gene)
) %>%
  filter(!is.na(chr), !is.na(bp))


# ---- Cumulative-position layout (chromosomes laid end-to-end) -------------
build_layout <- function(df, chr_lengths) {
  # df: chr, bp columns (and others)
  # chr_lengths: named vector of chromosome lengths
  cum_starts <- c(0, cumsum(chr_lengths))[seq_along(chr_lengths)]
  names(cum_starts) <- names(chr_lengths)
  df %>%
    mutate(chr_str = as.character(chr),
           cum_bp = cum_starts[chr_str] + bp)
}

# Parasite chromosome lengths — derive from data (max observed bp + 10% buffer)
para_lens <- parasite_pts %>%
  group_by(chr) %>%
  summarise(len = max(bp) * 1.05) %>%
  arrange(chr) %>%
  { setNames(.$len, as.character(.$chr)) }

# Host chromosome lengths — GRCh38 (data are GRCh38; see CONTEXT-project.md).
GRCH38_LENS <- c(
  "1"  = 248956422, "2"  = 242193529, "3"  = 198295559, "4"  = 190214555,
  "5"  = 181538259, "6"  = 170805979, "7"  = 159345973, "8"  = 145138636,
  "9"  = 138394717, "10" = 133797422, "11" = 135086622, "12" = 133275309,
  "13" = 114364328, "14" = 107043718, "15" = 101991189, "16" = 90338345,
  "17" = 83257441,  "18" = 80373285,  "19" = 58617616,  "20" = 64444167,
  "21" = 46709983,  "22" = 50818468
)
host_chrs <- as.character(sort(unique(host_pts$chr)))
host_lens <- GRCH38_LENS[host_chrs]
host_lens[is.na(host_lens)] <- max(host_pts$bp) * 1.05  # fallback

parasite_pts <- build_layout(parasite_pts, para_lens)
host_pts     <- build_layout(host_pts,     host_lens)

# Chromosome label positions (midpoints) for x-axis ticks
para_label_x <- map_dbl(names(para_lens), function(ch) {
  ch_data <- parasite_pts %>% filter(chr_str == ch)
  if (nrow(ch_data) == 0) return(NA_real_)
  mean(range(ch_data$cum_bp))
})
para_label_df <- tibble(chr_str = names(para_lens), x = para_label_x) %>%
  filter(!is.na(x))

host_label_x <- map_dbl(names(host_lens), function(ch) {
  ch_cum_start <- sum(host_lens[match(seq_len(which(names(host_lens) == ch) - 1),
                                       seq_along(host_lens))])
  ch_cum_start + host_lens[ch] / 2
})
host_label_df <- tibble(chr_str = names(host_lens), x = host_label_x)


# ---- Per-anchor and scan-wide thresholds (annotation reference lines) -----
# Approximate scan-wide thresholds derived earlier:
#   Scan A: 0.05 / (46 * 67e3) = 1.6e-8 → -log10 ~ 7.8
#   Scan B: 0.05 / (66 * 2e6)  = 3.8e-10 → -log10 ~ 9.4
PA_SCAN_A_SW <- -log10(1.6e-8)
PA_SCAN_B_SW <- -log10(3.8e-10)


# ---- Top half: parasite genome --------------------------------------------
parasite_pts <- parasite_pts %>%
  mutate(logp = -log10(p),
         scan_factor = factor(scan, levels = c("Scan A (host-anchored)",
                                                 "Scan B (parasite-anchored)")))

# Manual alternating chr backdrop (light grey bands)
chr_bands_para <- tibble(chr_str = names(para_lens),
                         band = rep(c(0, 1), length.out = length(para_lens))) %>%
  mutate(start = cumsum(c(0, head(para_lens, -1))),
         end   = cumsum(para_lens))

p_top <- ggplot() +
  geom_rect(data = chr_bands_para %>% filter(band == 1),
            aes(xmin = start, xmax = end, ymin = -Inf, ymax = Inf),
            fill = "grey95") +
  # Per-scan scan-wide thresholds, colour-matched to scan
  geom_hline(yintercept = PA_SCAN_A_SW, linetype = "dashed",
             colour = COL_SCAN_A, linewidth = 0.4) +
  geom_hline(yintercept = PA_SCAN_B_SW, linetype = "dashed",
             colour = COL_SCAN_B, linewidth = 0.4) +
  # All points: shape 21 (fill = scan colour); sw-passing points get bigger
  geom_point(data = parasite_pts %>% filter(!passes_sw),
             aes(x = cum_bp, y = logp, fill = scan_factor),
             shape = 21, size = 1.7, stroke = 0.15, colour = "grey30",
             alpha = 0.65) +
  geom_point(data = parasite_pts %>% filter(passes_sw),
             aes(x = cum_bp, y = logp, fill = scan_factor),
             shape = 21, size = 3.4, stroke = 0.55, colour = "black",
             alpha = 0.95) +
  scale_fill_manual(values = c("Scan A (host-anchored)" = COL_SCAN_A,
                                "Scan B (parasite-anchored)" = COL_SCAN_B)) +
  scale_x_continuous(breaks = para_label_df$x,
                     labels = para_label_df$chr_str,
                     expand = c(0.005, 0.005)) +
  scale_y_continuous(name = expression(-log[10] * "(" * italic(p) * ")"),
                     expand = expansion(mult = c(0, 0.05))) +
  labs(x = "Parasite chromosome") +
  theme_csqtl() +
  theme(legend.position = "top")


# ---- Bottom half: host genome (mirrored — negative y) ----------------------
host_pts <- host_pts %>%
  mutate(logp = -log10(p),
         logp_mirror = -logp,
         scan_factor = factor(scan, levels = c("Scan A (host-anchored)",
                                                 "Scan B (parasite-anchored)")))

chr_bands_host <- tibble(chr_str = names(host_lens),
                         band = rep(c(0, 1), length.out = length(host_lens))) %>%
  mutate(start = cumsum(c(0, head(host_lens, -1))),
         end   = cumsum(host_lens))

p_bot <- ggplot() +
  geom_rect(data = chr_bands_host %>% filter(band == 1),
            aes(xmin = start, xmax = end, ymin = -Inf, ymax = Inf),
            fill = "grey95") +
  geom_hline(yintercept = -PA_SCAN_A_SW, linetype = "dashed",
             colour = COL_SCAN_A, linewidth = 0.4) +
  geom_hline(yintercept = -PA_SCAN_B_SW, linetype = "dashed",
             colour = COL_SCAN_B, linewidth = 0.4) +
  geom_point(data = host_pts %>% filter(!passes_sw),
             aes(x = cum_bp, y = logp_mirror, fill = scan_factor),
             shape = 21, size = 1.7, stroke = 0.15, colour = "grey30",
             alpha = 0.65) +
  geom_point(data = host_pts %>% filter(passes_sw),
             aes(x = cum_bp, y = logp_mirror, fill = scan_factor),
             shape = 21, size = 3.4, stroke = 0.55, colour = "black",
             alpha = 0.95) +
  scale_fill_manual(values = c("Scan A (host-anchored)" = COL_SCAN_A,
                                "Scan B (parasite-anchored)" = COL_SCAN_B)) +
  scale_x_continuous(breaks = host_label_df$x,
                     labels = host_label_df$chr_str,
                     expand = c(0.005, 0.005),
                     position = "top") +
  scale_y_continuous(
    name = expression(-log[10] * "(" * italic(p) * ")"),
    labels = function(x) -x,
    expand = expansion(mult = c(0.05, 0))) +
  labs(x = "Host chromosome") +
  theme_csqtl() +
  theme(legend.position = "none",
        axis.title.x = element_text(margin = margin(t = 8)))


# ---- Assemble (use patchwork if available; else gridExtra; else save as 2 panels) -----
combined <- tryCatch({
  library(patchwork)
  p_top / p_bot
}, error = function(e) {
  message("patchwork not available — saving two separate PNGs")
  NULL
})

if (!is.null(combined)) {
  ggsave(file.path(FIG_DIR, "csqtl_mirror_manhattan.png"), combined,
         width = 15, height = 7, dpi = 300, bg = "white")
  ggsave(file.path(FIG_DIR, "csqtl_mirror_manhattan.svg"), combined,
         width = 15, height = 7, bg = "white")
  ggsave(file.path(FIG_DIR, "csqtl_mirror_manhattan.pdf"), combined,
         width = 15, height = 7, bg = "white")
} else {
  ggsave(file.path(FIG_DIR, "csqtl_top_parasite.png"), p_top,
         width = 15, height = 4, dpi = 300, bg = "white")
  ggsave(file.path(FIG_DIR, "csqtl_bottom_host.png"), p_bot,
         width = 15, height = 4, dpi = 300, bg = "white")
}

cat("Wrote figures to:", FIG_DIR, "\n")
cat("Parasite points:", nrow(parasite_pts),
    " (sw-significant:", sum(parasite_pts$passes_sw, na.rm = TRUE), ")\n")
cat("Host points:    ", nrow(host_pts),
    " (sw-significant:", sum(host_pts$passes_sw, na.rm = TRUE), ")\n")
