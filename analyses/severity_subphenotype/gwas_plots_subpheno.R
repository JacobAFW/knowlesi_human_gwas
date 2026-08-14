#!/usr/bin/Rscript
#!/usr/bin/env R 4.3.1
#
# gwas_plots_subpheno.R — sub-phenotype variant of gwas_plots_hg_updated.R
# ---------------------------------------------------------------------------
# IDENTICAL to gwas_plots_hg_updated.R (same sig/sug/lambda table outputs, same
# plotting functions + aesthetics) EXCEPT the per-model Manhattan and QQ PNGs are
# gated behind MAKE_PLOTS (default FALSE) — for the ~7 binary sub-phenotype scans
# we don't need a full Manhattan/QQ each; we need the hit tables for the
# new-vs-overlap comparison and locus-zooms. The plotting functions are left
# untouched so aesthetics stay uniform if a specific phenotype's Manhattan/QQ is
# wanted later (set MAKE_PLOTS <- TRUE, or run the original plotter on that
# phenotype's testing table). Downstream file outputs (sig_snps_*, sug_snps_*,
# lambda_*) are UNCHANGED.

# Packages
library(tidyverse)
library(data.table)
library(scales)
library(QCEWAS)
library(ggExtra)
library(ggrepel)

# ---- toggle: render Manhattan/QQ PNGs? (OFF for sub-phenotype scans) ----
MAKE_PLOTS <- FALSE

# ---------------------------------------------------------------------------
# Load Axiom annotation file once — used for lead-SNP gene-name labelling
# ---------------------------------------------------------------------------
axiom_annot_path <- "/g/data/pq84/malaria/Parasite_and_human_genetic_risk_factors_for_Pk_malaria/human_genomics/axiom_array/data/axiom_lib_data/Axiom_Pk_mal.na36.r1.a1.annot.csv"

# Helper: extract first non-missing gene symbol from the "Associated Gene" field
extract_gene_name <- function(assoc_gene) {
  if (is.na(assoc_gene) || assoc_gene == "---") return(NA_character_)
  entries <- str_split(assoc_gene, " /// ")[[1]]
  for (entry in entries) {
    parts <- str_split(str_trim(entry), " // ")[[1]]
    if (length(parts) >= 5 && str_trim(parts[5]) != "---" && str_trim(parts[5]) != "") {
      return(str_trim(parts[5]))
    }
  }
  NA_character_
}

axiom_anno_df <- read_csv(axiom_annot_path, comment = "#", show_col_types = FALSE) %>%
  mutate(
    rsid_final = coalesce(
      na_if(`dbSNP RS ID`,    "---"),
      na_if(`Extended RSID`, "---"),
      na_if(cust_rsid,        "---")
    ),
    gene_name = map_chr(`Associated Gene`, extract_gene_name)
  ) %>%
  filter(!is.na(rsid_final)) %>%
  distinct(rsid_final, .keep_all = TRUE) %>%
  select(rsid_final, gene_name)

# Human GWAS p-value threshold
p_cutoff <- 0.00000005
p_cutoff_sug <- 0.00005

# Two viridis colours for alternating chromosomes (colourblind-friendly, no yellow)
viridis_alt <- c("#3B528BFF", "#21908CFF")

# Manhattan (unchanged — aesthetics preserved)
my_manhattan <- function(gwasResults, annotate_leads = TRUE){
  gwasResults <- gwasResults %>%
    rename(rsID = SNP) %>%
    mutate(Chr = as.factor(as.numeric(as.character(Chr)))) %>%
    arrange(Chr, ChrPos)
  gwasResults <- gwasResults %>%
    add_column(SNP = 1:nrow(.))
  chr_labels <- gwasResults %>%
    group_by(Chr) %>%
    summarise(center = mean(SNP), .groups = "drop")
  n_chrs <- nlevels(gwasResults$Chr)
  chr_colours <- setNames(
    rep(viridis_alt, length.out = n_chrs),
    levels(gwasResults$Chr)
  )
  gwasResults <- gwasResults %>%
    mutate(
      logP  = -log10(PValue),
      sig   = logP > -log10(p_cutoff),
      size  = ifelse(sig, scales::rescale(logP, to = c(2.5, 5)), 1),
      alpha = ifelse(sig, 1, 0.5)
    )
  y_max <- max(gwasResults$logP, na.rm = TRUE) * 1.08
  ggplot(gwasResults, aes(x = SNP, y = logP, colour = Chr, size = size, alpha = alpha)) +
    geom_point() +
    geom_hline(yintercept = -log10(p_cutoff),     linetype = "dashed", linewidth = 0.8, colour = "grey30") +
    geom_hline(yintercept = -log10(p_cutoff_sug), linetype = "dotted", linewidth = 0.8, colour = "grey50") +
    annotate("text", x = Inf, y = -log10(p_cutoff)     + y_max * 0.02,
             label = "Genome-wide significance", hjust = 1.05, size = 7, colour = "grey30") +
    annotate("text", x = Inf, y = -log10(p_cutoff_sug) + y_max * 0.02,
             label = "Suggestive significance",  hjust = 1.05, size = 7, colour = "grey50") +
    scale_colour_manual(values = chr_colours) +
    scale_size_identity() +
    scale_alpha_identity() +
    scale_x_continuous(
      breaks = chr_labels$center,
      labels = chr_labels$Chr,
      expand = expansion(mult = c(0.005, 0.005))
    ) +
    scale_y_continuous(
      limits = c(0, y_max),
      expand = expansion(mult = c(0.01, 0))
    ) +
    labs(
      x = "Chromosome",
      y = expression(-log[10](italic(p)))
    ) +
    theme_classic(base_size = 14, base_family = "sans") +
    theme(
      axis.line        = element_line(colour = "black", linewidth = 0.8),
      axis.text        = element_text(colour = "black", size = 18),
      axis.title       = element_text(size = 22),
      axis.ticks       = element_line(linewidth = 0.8),
      axis.ticks.length = unit(0.2, "cm"),
      legend.position  = "none"
    ) -> p

  if (annotate_leads) {
    sig_hits <- gwasResults %>%
      filter(sig) %>%
      arrange(Chr, ChrPos)
    if (nrow(sig_hits) > 0) {
      sig_hits <- sig_hits %>%
        arrange(PValue) %>%
        mutate(locus = NA_integer_)
      locus_id  <- 0L
      lead_rows <- integer(0)
      for (i in seq_len(nrow(sig_hits))) {
        if (is.na(sig_hits$locus[i])) {
          locus_id <- locus_id + 1L
          sig_hits$locus[i] <- locus_id
          lead_rows <- c(lead_rows, i)
          same_chr  <- sig_hits$Chr == sig_hits$Chr[i]
          within_500kb <- abs(sig_hits$ChrPos - sig_hits$ChrPos[i]) <= 500000
          sig_hits$locus[same_chr & within_500kb & is.na(sig_hits$locus)] <- locus_id
        }
      }
      lead_snps <- sig_hits[lead_rows, ] %>%
        left_join(axiom_anno_df, by = c("rsID" = "rsid_final")) %>%
        mutate(
          rsID_clean = if_else(
            str_detect(rsID, "^[0-9XY]+:[0-9]+:[A-Z]+:[A-Z]+$"),
            paste0("chr", str_replace(rsID, ":[A-Z]+:[A-Z]+$", "")),
            rsID
          ),
          label = coalesce(gene_name, rsID_clean)
        )
      p <- p +
        ggrepel::geom_text_repel(
          data          = lead_snps,
          aes(x = SNP, y = logP, label = label),
          inherit.aes   = FALSE,
          colour        = "black",
          fontface      = "italic",
          size          = 6,
          box.padding   = 0.5,
          point.padding = 0.3,
          min.segment.length = 0.2,
          max.overlaps  = Inf
        )
    }
  }
  p
}

# QQ Plot (unchanged — aesthetics preserved)
my_qq_plot <- function(gwasResults) {
    pvector <- gwasResults %>%
        filter(PValue > 0 & PValue < 1 & !is.na(PValue) & !is.nan(PValue) & is.finite(PValue)) %>%
        pull(PValue)
    o = -log10(sort(pvector, decreasing = FALSE))
    e = -log10(ppoints(length(pvector)))
    tmp_plot <- as.data.frame(o) %>%
        cbind(as.data.frame(e)) %>%
        ggplot(aes(x = e, y = o)) +
            geom_point(colour = "#21908CFF", alpha = 0.6, size = 1.2) +
            xlab(expression(Expected ~ ~-log[10](italic(p)))) +
            ylab(expression(Observed ~ ~-log[10](italic(p)))) +
            geom_abline(colour = "#3B528BFF", linewidth = 1.0)  +
            theme_classic(base_size = 14, base_family = "sans") +
            theme(
                axis.line         = element_line(colour = "black", linewidth = 0.8),
                axis.text         = element_text(colour = "black", size = 14),
                axis.title        = element_text(size = 16),
                axis.ticks        = element_line(linewidth = 0.8),
                axis.ticks.length = unit(0.2, "cm"),
                legend.position   = "none"
            ) +
            scale_x_continuous(expand = expansion(mult = c(0.001, 0.05)))  +
            scale_y_continuous(expand = expansion(mult = c(0.001, 0.05)))
    ggMarginal(tmp_plot, type = "histogram", bins = 50)
}

# lambda (unchanged)
my_lambda <- function(gwasResults){
    gwasResults %>%
        select(PValue) %>%
        na.omit() %>%
        pull() %>%
        P_lambda()
}

# Pulling it all together — sig/sug/lambda writes UNCHANGED; Manhattan/QQ gated by MAKE_PLOTS
my_gwas_outputs <- function(file_path){
    gwasResults <- read_tsv(file_path) %>%
        mutate(Chr = as.factor(Chr),
            SNP = str_remove(SNP, "ordered_PKNH_"),
            SNP = str_remove(SNP, "new"),
            SNP = as.factor(SNP))

    if (MAKE_PLOTS) {
        man_ggplot <- my_manhattan(gwasResults)
        ggsave(paste0("manhattan_", str_remove(file_path, ".tsv"), ".png"), dpi = 300, width = 18, height = 6, units = "cm", scale = 3.5, man_ggplot)

        qq_ggplot <- my_qq_plot(gwasResults)
        ggsave(paste0("qq_", str_remove(file_path, ".tsv"), ".png"), dpi = 300, qq_ggplot)
    }

    my_lambda(gwasResults) %>%
        write.table(paste0("lambda_", str_remove(file_path, ".tsv"), ".txt"), col.names = FALSE, sep = "\t")

    gwasResults %>%
        filter(PValue < p_cutoff) %>%
        write.table(paste0("sig_snps_", str_remove(file_path, ".tsv"), ".txt"), col.names = FALSE, sep = "\t")

    gwasResults %>%
        filter(PValue < p_cutoff_sug) %>%
        write.table(paste0("sug_snps_", str_remove(file_path, ".tsv"), ".txt"), col.names = FALSE, sep = "\t")
}

gwasResults_path_list <- list.files(pattern="^testing")

for (i in gwasResults_path_list){
    my_gwas_outputs(paste0(i))
}
