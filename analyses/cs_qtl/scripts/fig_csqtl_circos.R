#!/usr/bin/env Rscript
#
# Figure: cs-QTL Circos chord diagram (Option B)
# -----------------------------------------------
# Circular layout with two organism arcs:
#   - Right semicircle: 14 P. knowlesi chromosomes
#   - Left semicircle:  22 human autosomes
# Chords connect each scan-wide-significant cross-organism (anchor, hit) pair.
# Chord thickness encodes -log10(p); colour encodes scan direction.
# The two pairs passing scan-wide MTC in BOTH directions are highlighted in red
# (the "reciprocal" finding, even though strict reciprocal replication failed
# the permutation test — these are still the strongest individual hits).
#
# Outputs: figures/csqtl_circos.{png,svg,pdf}
#
# Run locally on Mac: Rscript scripts/fig_csqtl_circos.R
# Requires: circlize, tidyverse

suppressPackageStartupMessages({
  library(tidyverse)
  library(circlize)
})

# ---- Paths -----------------------------------------------------------------
BASE_DIR    <- "/Users/jacobwestaway/Desktop/Menzies/Publications/Human_GWAS/drafts/cs_qtl_v2"
RESULTS_DIR <- file.path(BASE_DIR, "results")
FIG_DIR     <- file.path(BASE_DIR, "figures")
dir.create(FIG_DIR, showWarnings = FALSE, recursive = TRUE)

# Palette — contrast chord vs. arc on each side for chord visibility
# Host side:     viridis green arc, inferno orange chords
# Parasite side: inferno red arc,   viridis deep purple chords
COL_SCAN_A  <- "#f57d15"  # inferno orange      — host-anchored chords (Scan A)
COL_SCAN_B  <- "#414487"  # viridis deep purple — parasite-anchored chords (Scan B)
COL_SW_BOTH <- "#fca50a"  # inferno yellow — reserved for reciprocal-locus pairs
COL_HOST_BG <- "#22a884"  # viridis green for human chromosome arcs
COL_PARA_BG <- "#d44842"  # inferno red for parasite chromosome arcs


# ---- Load + harmonise ------------------------------------------------------
scan_a   <- read_tsv(file.path(RESULTS_DIR, "host_anchored_sig_clumped_leads_annotated.tsv"),
                     show_col_types = FALSE)
scan_b   <- read_tsv(file.path(RESULTS_DIR, "parasite_anchored_sig_clumped_leads_annotated.tsv"),
                     show_col_types = FALSE)
host_pos <- read_tsv(file.path(RESULTS_DIR, "host_anchor_positions.tsv"),
                     show_col_types = FALSE)

# Scan B parasite-anchor positions parsed from anchor ID
sb_match <- str_match(scan_b$anchor, "ordered_PKNH_(\\d+)_v2_(\\d+)")
scan_b <- scan_b %>%
  mutate(parasite_chr = as.integer(sb_match[, 2]),
         parasite_bp  = as.integer(sb_match[, 3]))

# Scan A host-anchor positions (join from host_anchor_positions.tsv)
scan_a_pos <- scan_a %>%
  left_join(host_pos %>% select(host_anchor, host_chr, host_bp),
            by = c("host_anchor_id" = "host_anchor")) %>%
  filter(!is.na(host_chr), !is.na(host_bp))


# ---- Build chord set (scan-wide-significant only) --------------------------
chords_a <- scan_a_pos %>%
  filter(passes_scan_wide) %>%
  transmute(host_chr   = paste0("h", as.integer(host_chr)),
            host_bp1   = as.integer(host_bp),
            host_bp2   = as.integer(host_bp) + 1L,
            para_chr   = sprintf("p%02d", as.integer(Chr)),
            para_bp1   = as.integer(ChrPos),
            para_bp2   = as.integer(ChrPos) + 1L,
            p          = PValue,
            scan       = "Scan A",
            host_gene  = host_anchor_gene,
            para_gene  = parasite_hit_gene)

chords_b <- scan_b %>%
  filter(passes_scan_wide, !is.na(Chr), !is.na(ChrPos)) %>%
  transmute(host_chr   = paste0("h", as.integer(Chr)),
            host_bp1   = as.integer(ChrPos),
            host_bp2   = as.integer(ChrPos) + 1L,
            para_chr   = sprintf("p%02d", parasite_chr),
            para_bp1   = parasite_bp,
            para_bp2   = parasite_bp + 1L,
            p          = PValue,
            scan       = "Scan B",
            host_gene  = host_hit_gene,
            para_gene  = parasite_anchor_gene)

chords <- bind_rows(chords_a, chords_b) %>%
  mutate(logp = -log10(p),
         # Thickness proportional to -log10(p), capped for readability
         lwd  = pmin(pmax(logp / 4, 0.4), 3.5))

# Identify reciprocal pairs (chr14 + chr08 from earlier analysis): chord pairs
# where the SAME (host_chr, host_bp ±500kb, para_chr, para_bp ±100kb) appears
# in both scans.
recip_a <- chords_a %>%
  inner_join(chords_b,
             by = c("host_chr" = "host_chr", "para_chr" = "para_chr"),
             suffix = c("_a", "_b")) %>%
  filter(abs(host_bp1_a - host_bp1_b) <= 500000L,
         abs(para_bp1_a - para_bp1_b) <= 100000L)

recip_keys <- bind_rows(
  recip_a %>% transmute(key = paste(host_chr, para_chr, host_bp1_a, para_bp1_a, sep = "|")),
  recip_a %>% transmute(key = paste(host_chr, para_chr, host_bp1_b, para_bp1_b, sep = "|"))
) %>% distinct()

chords <- chords %>%
  mutate(key = paste(host_chr, para_chr, host_bp1, para_bp1, sep = "|"),
         is_recip = key %in% recip_keys$key)

cat(sprintf("Scan A SW chords: %d\n", nrow(chords_a)))
cat(sprintf("Scan B SW chords: %d\n", nrow(chords_b)))
cat(sprintf("Reciprocal locus chords (highlighted): %d\n", sum(chords$is_recip)))


# ---- Build sector layout (human chromosomes + parasite chromosomes) -------
# GRCh38 chromosome lengths (data are GRCh38; see CONTEXT-project.md)
GRCH38_LENS <- c(
  "h1"  = 248956422, "h2"  = 242193529, "h3"  = 198295559, "h4"  = 190214555,
  "h5"  = 181538259, "h6"  = 170805979, "h7"  = 159345973, "h8"  = 145138636,
  "h9"  = 138394717, "h10" = 133797422, "h11" = 135086622, "h12" = 133275309,
  "h13" = 114364328, "h14" = 107043718, "h15" = 101991189, "h16" = 90338345,
  "h17" = 83257441,  "h18" = 80373285,  "h19" = 58617616,  "h20" = 64444167,
  "h21" = 46709983,  "h22" = 50818468
)

# Use approximate P. knowlesi A1H1 chromosome lengths
# (largest observed bp per chromosome × 1.05 for buffer)
para_lens_obs <- chords %>%
  group_by(para_chr) %>%
  summarise(len = max(para_bp1) * 1.05) %>%
  arrange(para_chr) %>%
  { setNames(.$len, .$para_chr) }

# Ensure all 14 parasite chromosomes are present (pad to 3.5 Mb if missing)
for (i in 1:14) {
  ch <- sprintf("p%02d", i)
  if (!ch %in% names(para_lens_obs)) {
    para_lens_obs[ch] <- 3500000
  }
}
para_lens_obs <- para_lens_obs[sprintf("p%02d", 1:14)]

# Scale parasite arcs up so they're visible alongside human chromosomes.
# Human total ≈ 2.9 Gb; parasite total ≈ 24 Mb. Scaling factor ≈ 25 to make
# parasite arc occupy roughly half the circle.
PARA_SCALE <- 25
para_lens_scaled <- para_lens_obs * PARA_SCALE

all_sectors <- c(GRCH38_LENS, para_lens_scaled)
sector_data <- tibble(sector = names(all_sectors),
                      start  = 0,
                      end    = unname(all_sectors),
                      organism = ifelse(str_starts(names(all_sectors), "h"),
                                        "host", "parasite"))


# ---- Plot ------------------------------------------------------------------
plot_csqtl_circos <- function(out_path, width_in = 8, height_in = 8, png_res = 300) {
  if (str_ends(out_path, "\\.png")) {
    png(out_path, width = width_in, height = height_in,
        units = "in", res = png_res, bg = "white")
  } else if (str_ends(out_path, "\\.svg")) {
    svglite::svglite(out_path, width = width_in, height = height_in, bg = "white")
  } else if (str_ends(out_path, "\\.pdf")) {
    pdf(out_path, width = width_in, height = height_in, bg = "white")
  }

  circos.clear()
  circos.par(
    track.height = 0.06,
    gap.after = c(rep(0.5, 21), 8, rep(0.5, 13), 8),  # gaps between organisms
    start.degree = 90,
    canvas.xlim = c(-1.3, 1.3),
    canvas.ylim = c(-1.3, 1.3),
    cell.padding = c(0.02, 0, 0.02, 0)
  )

  circos.initialize(factors = sector_data$sector, xlim = sector_data %>% select(start, end) %>% as.matrix())

  # Outer track — chromosome bands with labels
  # facing = "bending.inside" with niceFacing = TRUE gives consistent tangent
  # orientation around the circle without the chr22 flip artefact (facing =
  # "inside" interacts badly with niceFacing at sector boundaries).
  circos.track(ylim = c(0, 1), track.height = 0.06, bg.border = NA,
               panel.fun = function(x, y) {
    sector <- get.cell.meta.data("sector.index")
    is_host <- str_starts(sector, "h")
    chr_num <- str_remove(sector, "^[hp]") %>% str_remove("^0")
    fill <- ifelse(is_host, COL_HOST_BG, COL_PARA_BG)

    circos.rect(get.cell.meta.data("xlim")[1],
                0,
                get.cell.meta.data("xlim")[2],
                1,
                col = fill, border = "white")

    # Label — tangent to circle. niceFacing = FALSE so chromosomes at the
    # south meridian (~chr22) don't flip relative to their neighbours.
    # Short numbers stay readable in any orientation.
    xrange <- get.cell.meta.data("xrange")
    if (xrange > (if (is_host) 30e6 else 0.5e6 * PARA_SCALE)) {
      circos.text(mean(get.cell.meta.data("xlim")), 0.5,
                  chr_num, facing = "bending.inside",
                  niceFacing = FALSE, cex = 0.7, col = "white")
    }
  })

  # Organism arc labels — placed just outside the chromosome track.
  # Chord starts are pulled inward (rou = 0.82 below) so labels are not crowded.
  highlight.sector(sector.index = paste0("h", 1:22),
                   track.index = 1, col = NA,
                   text = "Host (GRCh38)", facing = "bending.outside",
                   niceFacing = TRUE, text.col = COL_HOST_BG,
                   cex = 1.0, text.vjust = -1.5)
  highlight.sector(sector.index = sprintf("p%02d", 1:14),
                   track.index = 1, col = NA,
                   text = "Parasite (P. knowlesi A1H1)", facing = "bending.outside",
                   niceFacing = TRUE, text.col = COL_PARA_BG,
                   cex = 1.0, text.vjust = -1.5)

  # Draw chords — non-reciprocal first (so reciprocal sit on top).
  # rou = 0.82 pulls chord endpoints inward, leaving radial space outside
  # the chromosome track for organism arc labels.
  CHORD_ROU <- 0.82
  draw_chord <- function(row) {
    h_chr <- row$host_chr; p_chr <- row$para_chr
    h_bp  <- row$host_bp1
    p_bp_scaled <- row$para_bp1 * PARA_SCALE
    if (row$is_recip) {
      col <- adjustcolor(COL_SW_BOTH, alpha.f = 0.9)
    } else if (row$scan == "Scan A") {
      col <- adjustcolor(COL_SCAN_A, alpha.f = 0.55)
    } else {
      col <- adjustcolor(COL_SCAN_B, alpha.f = 0.45)
    }
    circos.link(h_chr, h_bp, p_chr, p_bp_scaled,
                col = col, lwd = row$lwd, border = NA,
                rou1 = CHORD_ROU, rou2 = CHORD_ROU)
  }

  for (i in seq_len(nrow(chords))) {
    if (!chords$is_recip[i]) draw_chord(chords[i, ])
  }
  for (i in seq_len(nrow(chords))) {
    if (chords$is_recip[i]) draw_chord(chords[i, ])
  }

  # Legend (manual, bottom)
  legend("bottomleft",
         legend = c("Scan A — host-anchored",
                    "Scan B — parasite-anchored"),
         lwd = c(2, 2),
         col = c(COL_SCAN_A, COL_SCAN_B),
         bty = "n", cex = 0.85, inset = c(0, 0.02))

  legend("bottomright",
         legend = c("Thicker chord = stronger p"),
         bty = "n", cex = 0.75, inset = c(0, 0.02),
         text.col = "grey40")

  circos.clear()
  dev.off()
}

plot_csqtl_circos(file.path(FIG_DIR, "csqtl_circos.png"),
                  width_in = 9, height_in = 9, png_res = 300)
plot_csqtl_circos(file.path(FIG_DIR, "csqtl_circos.svg"),
                  width_in = 9, height_in = 9)
plot_csqtl_circos(file.path(FIG_DIR, "csqtl_circos.pdf"),
                  width_in = 9, height_in = 9)

cat("Wrote Circos figures to:", FIG_DIR, "\n")
cat("Total chords drawn:", nrow(chords), "\n")
cat("Reciprocal locus chords (red):", sum(chords$is_recip), "\n")
