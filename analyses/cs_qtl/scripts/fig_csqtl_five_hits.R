#!/usr/bin/env Rscript
# cs-QTL multi-panel — panel (c): the five scan-wide Scan A host-anchored hits,
# with their parasite partners, significance, and structural outcome.
# Self-contained (hard-coded from cs_qtl_results_draft + the AlphaFold/Foldseek summary).
# Run: Rscript fig_csqtl_five_hits.R   (needs tidyverse)

suppressPackageStartupMessages(library(tidyverse))
OUT <- "figures"; dir.create(OUT, showWarnings = FALSE)

hits <- tribble(
  ~host_gene, ~host_snp,    ~parasite_locus,            ~parasite_gene,   ~pf_ortholog,    ~p,        ~structure,
  "NLRP3",    "rs139814109","parasite chr14:956,760",   "PKA1H_140026800","—",       3.0e-9,    "No confident model",
  "AGPAT4",   "rs75309819", "parasite chr14:1,651,790", "PKA1H_140043700","PF3D7_1218900",3.6e-9,    "WD40 β-propeller",
  "AGPAT4",   "rs75309819", "parasite chr8:1,526,279",  "PKA1H_080038200","—",       3.8e-9,    "No confident model",
  "intergenic","rs77476390","parasite chr14:658,694",   "PKA1H_140019400","PF3D7_1313600",9.0e-10,   "CLU / CLUH protein",
  "MROH3P",   "rs502658",   "parasite chr3:143,416",    "PKA1H_030007700","—",       1.8e-10,   "ARM repeat (sequence only)"
) %>%
  mutate(
    logp  = -log10(p),
    label = sprintf("%s (%s)  →  %s", host_gene, host_snp, parasite_locus),
    resolved = structure %in% c("WD40 β-propeller", "CLU / CLUH protein")
  ) %>%
  arrange(logp) %>% mutate(label = factor(label, levels = label))

# Scan A scan-wide Bonferroni: 0.05 / (n_anchors x n_partner_SNPs)
# Per cs_qtl_host_anchored.Rmd line 479: 0.05 / (46 anchors x ~67k parasite SNPs)
# = 1.62e-8. Empirically consistent with passes_scan_wide flag in leads tsv.
sw_thresh <- -log10(0.05 / (46 * 67000))

pub_theme <- theme_classic(base_size = 14) +
  theme(panel.grid = element_blank(), legend.position = "bottom",
        text = element_text(color = "black", size = 13),
        axis.title = element_text(size = 14), axis.text = element_text(size = 12, color = "black"),
        axis.line = element_line(color = "black", linewidth = 0.4),
        axis.ticks = element_line(color = "black", linewidth = 0.4))

p <- ggplot(hits, aes(logp, label, colour = resolved)) +
  geom_vline(xintercept = sw_thresh, linetype = "dashed",
             colour = "grey40", linewidth = 0.4) +
  geom_segment(aes(x = 0, xend = logp, yend = label), linewidth = 0.6) +
  geom_point(size = 4) +
  geom_text(aes(label = structure), hjust = -0.08, size = 3.2, colour = "black") +
  scale_colour_manual(values = c(`TRUE` = "#22a884", `FALSE` = "#7a7a7a"),
                      labels = c(`TRUE` = "Structurally resolved", `FALSE` = "Not assignable"),
                      name = NULL) +
  scale_x_continuous(expand = expansion(mult = c(0.01, 0.6))) +
  labs(x = expression(-log[10](italic(p))~"(cs-QTL co-segregation)"), y = NULL) +
  pub_theme

ggsave(file.path(OUT, "csqtl_five_hits.png"), p, width = 9, height = 6.2, dpi = 300)
ggsave(file.path(OUT, "csqtl_five_hits.svg"), p, width = 9, height = 6.2)
message("wrote figures/csqtl_five_hits.{png,svg}")
