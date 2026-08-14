#!/usr/bin/env Rscript
# DESeq2 parasitaemia volcano with ggrepel labels for the convergent gene set; matches deseq2_volcano.png style.

suppressPackageStartupMessages({
  library(tidyverse); library(ggrepel)
})

D <- "/path/to/Human_GWAS/Figures/Transcriptomics"

pub_theme <- theme_classic(base_size = 14) +
  theme(panel.grid = element_blank(), legend.position = "bottom",
        text = element_text(color = "black", size = 14),
        axis.title = element_text(size = 15, color = "black"),
        axis.text  = element_text(size = 13, color = "black"),
        axis.line  = element_line(color = "black", linewidth = 0.4),
        axis.ticks = element_line(color = "black", linewidth = 0.4),
        legend.title = element_text(size = 14), legend.text = element_text(size = 13))

res <- read_tsv(file.path(D, "deseq2_results_full.tsv"), show_col_types = FALSE) %>%
  filter(!is.na(padj)) %>%
  mutate(sig = padj < 0.05,
         neglog10p = -log10(padj))

labels_set <- c("NKAIN3","SLC13A2","IL18R1","VEGFA","NRP1","CD163",
                "C3","C8A","IFNG","IL10","HK2","PPARG")
to_label <- res %>% filter(gene %in% labels_set)

p <- ggplot(res, aes(log2FoldChange, neglog10p, colour = sig)) +
  geom_hline(yintercept = -log10(0.05), linetype = "dashed",
             colour = "black", linewidth = 0.3) +
  geom_vline(xintercept = 0, linetype = "dashed",
             colour = "black", linewidth = 0.3) +
  geom_point(size = 1.4, alpha = 0.7) +
  geom_point(data = to_label, colour = "black", size = 2.0) +
  geom_label_repel(data = to_label, aes(label = gene),
                   colour = "black", fill = alpha("white", 0.7),
                   label.size = 0, size = 3.4,
                   min.segment.length = 0,
                   box.padding = 0.4, point.padding = 0.2,
                   max.overlaps = Inf, seed = 1) +
  scale_colour_manual(values = c(`FALSE` = "grey70", `TRUE` = "#f57d15"),
                      breaks = "TRUE",
                      labels = c(`TRUE` = "adjusted P < 0.05"),
                      name = NULL) +
  labs(x = "log2 fold change",
       y = expression(-log[10]~"adjusted p-value")) +
  pub_theme

ggsave(file.path(D, "deseq2_volcano_labelled.png"),
       p, width = 7.5, height = 6.5, dpi = 300)
message("wrote deseq2_volcano_labelled.png")
