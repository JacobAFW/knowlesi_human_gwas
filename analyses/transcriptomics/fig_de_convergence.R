#!/usr/bin/env Rscript
# DE figure — panel (b): the host-response module where the parasitaemia GWAS and the
# transcriptome converge. Log2 fold-changes (DE, up with parasitaemia) grouped by axis.
# Pairs with the DESeq2 volcano (panel a). Self-contained (values from
# parasitemia_GWAS_vs_DE_overlap_summary.md). Run: Rscript fig_de_convergence.R  (needs tidyverse)

suppressPackageStartupMessages(library(tidyverse))
OUT <- "."; # writes here (Figures/Transcriptomics)

df <- tribble(
  ~axis,                         ~gene,        ~log2FC,
  "Direct GWAS×DE overlap",      "NKAIN3",     0.72,
  "Direct GWAS×DE overlap",      "SLC13A2",    0.64,
  "Direct GWAS×DE overlap",      "EPHA7",      0.71,
  "Direct GWAS×DE overlap",      "PRDM16",     0.60,
  "Direct GWAS×DE overlap",      "ADAMTS19",   0.69,
  "VEGF / angiogenesis (FLT1)",  "VEGFA",      0.46,
  "VEGF / angiogenesis (FLT1)",  "NRP1",       0.76,
  "VEGF / angiogenesis (FLT1)",  "HIF1A",      0.38,
  "VEGF / angiogenesis (FLT1)",  "EPAS1",      0.41,
  "NLRP3 / IL-18 inflammasome",  "IL18R1",     0.58,
  "NLRP3 / IL-18 inflammasome",  "PYCARD-AS1", 0.63,
  "NLRP3 / IL-18 inflammasome",  "IL1RL2",     0.67,
  "Heme-scavenging macrophage",  "CD163",      1.31,
  "Heme-scavenging macrophage",  "ARG1",       0.46,
  "Heme-scavenging macrophage",  "MARCO",      0.72,
  "Heme-scavenging macrophage",  "STAB1",      0.41,
  "Complement / acute-phase (HNF1A)", "C3",    0.47,
  "Complement / acute-phase (HNF1A)", "C8A",   0.79,
  "Immunometabolism (ACACA)",    "HK2",        0.57,
  "Immunometabolism (ACACA)",    "PPARG",      0.75,
  "NK IFN-γ / IL-10 (ERI1)",     "IFNG",       1.02,
  "NK IFN-γ / IL-10 (ERI1)",     "IL10",       1.01
)
axis_levels <- unique(df$axis)
df <- df %>%
  mutate(axis = factor(axis, levels = axis_levels)) %>%
  group_by(axis) %>% mutate(gene = fct_reorder(gene, log2FC)) %>% ungroup()

pub_theme <- theme_classic(base_size = 14) +
  theme(panel.grid = element_blank(), legend.position = "none",
        text = element_text(color = "black", size = 12),
        axis.title = element_text(size = 13), axis.text = element_text(size = 11, color = "black"),
        axis.text.y = element_text(face = "italic"),
        axis.line = element_line(color = "black", linewidth = 0.4),
        strip.text = element_text(size = 11, face = "bold"), strip.background = element_blank())

p <- ggplot(df, aes(log2FC, gene, colour = axis)) +
  geom_segment(aes(x = 0, xend = log2FC, yend = gene), linewidth = 0.6) +
  geom_point(size = 3) +
  facet_grid(axis ~ ., scales = "free_y", space = "free_y", switch = "y") +
  scale_colour_viridis_d(option = "D", end = 0.9) +
  scale_x_continuous(limits = c(0, 1.45), expand = expansion(mult = c(0, 0.02))) +
  labs(x = expression(log[2]~"fold-change (up with parasitaemia)"), y = NULL) +
  pub_theme + theme(strip.placement = "outside", strip.text.y.left = element_text(angle = 0, hjust = 1))

ggsave("de_convergence_module.png", p, width = 7.5, height = 8, dpi = 300)
ggsave("de_convergence_module.svg", p, width = 7.5, height = 8)
message("wrote de_convergence_module.{png,svg}")
