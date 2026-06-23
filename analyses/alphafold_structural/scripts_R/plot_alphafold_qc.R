#!/usr/bin/env Rscript
# Reproduce AlphaFold2 model-quality QC (pLDDT + PAE) for the five cs-QTL parasite
# models in the DE workflow style (pub_theme). Reads the ColabFold JSON outputs.
#
# Run from the alphafold_analyses directory (or set BASE):
#   Rscript scripts_R/plot_alphafold_qc.R
# Needs: tidyverse, jsonlite, patchwork.

suppressPackageStartupMessages({library(tidyverse); library(jsonlite); library(patchwork)})

BASE   <- "outputs"                              # contains <gene>_af/<run>/*.json
OUTDIR <- "scripts_R/qc_figures"; dir.create(OUTDIR, recursive = TRUE, showWarnings = FALSE)

# gene -> friendly label (note the two domain-core fragments)
labels <- c(
  PKA1H_140043700 = "PKA1H_140043700 (WD40)",
  PKA1H_140019400 = "PKA1H_140019400 (CLU core)",
  PKA1H_080038200 = "PKA1H_080038200 (chr8)",
  PKA1H_140026800 = "PKA1H_140026800 (NLRP3 partner)",
  PKA1H_030007700 = "PKA1H_030007700 (ARM core)")
gene_order <- names(labels)

pub_theme <- theme_classic(base_size = 14) +
  theme(panel.grid = element_blank(), legend.position = "bottom",
        text = element_text(color = "black", size = 13),
        axis.title = element_text(size = 14), axis.text = element_text(size = 11, color = "black"),
        axis.line = element_line(color = "black", linewidth = 0.4),
        axis.ticks = element_line(color = "black", linewidth = 0.4),
        strip.text = element_text(size = 12, color = "black"), strip.background = element_blank())

# AlphaFold pLDDT confidence bands
band_cols <- c("Very low (<50)" = "#FF7D45", "Low (50-70)" = "#FFDB13",
               "Confident (70-90)" = "#65CBF3", "Very high (>90)" = "#0053D6")
band <- function(x) cut(x, c(-Inf,50,70,90,Inf),
                        labels = names(band_cols), right = FALSE)

find1 <- function(gene, pat) {
  f <- list.files(file.path(BASE, paste0(gene, "_af")), pattern = pat,
                  recursive = TRUE, full.names = TRUE)
  if (length(f)) f[1] else NA_character_
}

# ---------------- pLDDT (per-residue) ----------------
plddt_df <- map_dfr(gene_order, function(g) {
  f <- find1(g, "scores_rank_001.*json$"); if (is.na(f)) return(NULL)
  p <- fromJSON(f)$plddt
  tibble(gene = g, residue = seq_along(p), plddt = p, conf = band(p))
}) %>% mutate(gene = factor(labels[gene], levels = labels[gene_order]))

mean_lab <- plddt_df %>% group_by(gene) %>%
  summarise(m = mean(plddt), .groups = "drop") %>%
  mutate(lab = sprintf("mean pLDDT = %.0f", m))

p_plddt <- ggplot(plddt_df, aes(residue, plddt)) +
  geom_point(aes(colour = conf), size = 0.5) +
  geom_hline(yintercept = c(50,70,90), linetype = "dashed", linewidth = 0.3, colour = "grey60") +
  geom_text(data = mean_lab, aes(x = Inf, y = 5, label = lab), hjust = 1.05, size = 3.5, inherit.aes = FALSE) +
  facet_wrap(~ gene, scales = "free_x", ncol = 1) +
  scale_colour_manual(name = NULL, values = band_cols, drop = FALSE) +
  scale_y_continuous(limits = c(0, 100)) +
  labs(x = "Residue", y = "pLDDT") +
  guides(colour = guide_legend(override.aes = list(size = 3))) +
  pub_theme
ggsave(file.path(OUTDIR, "alphafold_plddt_panel.png"), p_plddt, width = 7, height = 11, dpi = 300)

# ---------------- PAE (heatmaps) ----------------
pae_plot <- function(g) {
  f <- find1(g, "predicted_aligned_error.*json$"); if (is.na(f)) return(NULL)
  m <- fromJSON(f)$predicted_aligned_error
  df <- as.data.frame(as.table(as.matrix(m)))
  names(df) <- c("i","j","pae"); df$i <- as.integer(df$i); df$j <- as.integer(df$j)
  ggplot(df, aes(j, i, fill = pae)) + geom_raster() +
    scale_fill_viridis_c(option = "rocket", direction = -1, name = "PAE (Å)", limits = c(0, 30)) +
    scale_y_reverse() + coord_equal() +
    labs(title = labels[g], x = "Scored residue", y = "Aligned residue") +
    pub_theme + theme(legend.position = "right",
                      plot.title = element_text(size = 11), axis.text = element_text(size = 8))
}
pae_panels <- compact(map(gene_order, pae_plot))
p_pae <- wrap_plots(pae_panels, ncol = 2)
ggsave(file.path(OUTDIR, "alphafold_pae_panel.png"), p_pae, width = 11, height = 13, dpi = 300)

message("Wrote: ", file.path(OUTDIR, "alphafold_plddt_panel.png"), " and alphafold_pae_panel.png")
