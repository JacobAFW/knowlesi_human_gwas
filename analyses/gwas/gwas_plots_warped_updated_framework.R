#!/usr/bin/Rscript
#!/usr/bin/env R 4.3.1

# Packages
library(tidyverse)
library(scales)
library(QCEWAS)
library(ggExtra)
library(ggrepel)

# ---------------------------------------------------------------------------
# Load Axiom annotation file once — used for lead-SNP gene-name labelling
# ---------------------------------------------------------------------------
axiom_annot_path <- "/g/data/pq84/malaria/Parasite_and_human_genetic_risk_factors_for_Pk_malaria/human_genomics/axiom_array/data/axiom_lib_data/Axiom_Pk_mal.na36.r1.a1.annot.csv"

# Helper: extract first non-missing gene symbol from the "Associated Gene" field
# Format per entry (split by ' /// '): "transcript // relation // dist // --- // GENE // entrez // description"
extract_gene_name <- function(assoc_gene) {
  if (is.na(assoc_gene) || assoc_gene == "") return(NA_character_)
  entries <- str_split(assoc_gene, " /// ", simplify = TRUE)[1, ]
  for (entry in entries) {
    if (!is.na(entry) && entry != "") {
      parts <- str_split(entry, " // ", simplify = TRUE)
      if (length(parts) >= 5) {
        gene <- str_trim(parts[5])
        if (gene != "" && gene != "---") return(gene)
      }
    }
  }
  NA_character_
}

axiom_anno_df <- read_csv(axiom_annot_path, comment = "#", show_col_types = FALSE) %>%
  mutate(
    gene_name = map_chr(`Associated Gene`, extract_gene_name),
    Chromosome = as.numeric(Chromosome),
    `Physical Position` = as.numeric(`Physical Position`)
  ) %>%
  filter(!is.na(gene_name)) %>%
  distinct(Chromosome, `Physical Position`, .keep_all = TRUE) %>%
  select(Chromosome, `Physical Position`, gene_name)

# Human GWAS p-value thresholds (match severity script)
p_cutoff <- 0.00000005
p_cutoff_sug <- 0.00005

# Two viridis colours for alternating chromosomes (severity style)
viridis_alt <- c("#3B528BFF", "#21908CFF")

# Manhattan (severity-style look)
my_manhattan <- function(gwasResults, p_cutoff, annotate_leads = TRUE) {
  gwasResults <- gwasResults %>%
    mutate(
      Chr = as.factor(as.numeric(as.character(Chr))),
      ChrPos = as.numeric(as.character(ChrPos))
    ) %>%
    arrange(Chr, ChrPos) %>%
    add_column(SNP = 1:nrow(.))

  chr_labels <- gwasResults %>%
    group_by(Chr) %>%
    summarise(center = mean(SNP), .groups = "drop")

  n_chrs <- nlevels(gwasResults$Chr)
  chr_colours <- setNames(rep(viridis_alt, length.out = n_chrs), levels(gwasResults$Chr))

  gwasResults <- gwasResults %>%
    mutate(
      logP = -log10(PValue),
      sig = logP > -log10(p_cutoff),
      size = ifelse(sig, scales::rescale(logP, to = c(2.5, 5)), 1),
      alpha = ifelse(sig, 1, 0.5)
    )

  y_max <- max(gwasResults$logP, na.rm = TRUE) * 1.08

  ggplot(gwasResults, aes(x = SNP, y = logP, colour = Chr, size = size, alpha = alpha)) +
    geom_point() +
    geom_hline(yintercept = -log10(p_cutoff), linetype = "dashed", linewidth = 0.8, colour = "grey30") +
    geom_hline(yintercept = -log10(p_cutoff_sug), linetype = "dotted", linewidth = 0.8, colour = "grey50") +
    annotate("text", x = Inf, y = -log10(p_cutoff) + y_max * 0.02,
             label = "Genome-wide significance", hjust = 1.05, size = 7, colour = "grey30") +
    annotate("text", x = Inf, y = -log10(p_cutoff_sug) + y_max * 0.02,
             label = "Suggestive significance", hjust = 1.05, size = 7, colour = "grey50") +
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
      axis.line = element_line(colour = "black", linewidth = 0.8),
      axis.text = element_text(colour = "black", size = 18),
      axis.title = element_text(size = 22),
      axis.ticks = element_line(linewidth = 0.8),
      axis.ticks.length = unit(0.2, "cm"),
      legend.position = "none"
    ) -> p

  # ---- Lead-SNP annotation ------------------------------------------------
  if (annotate_leads) {
    # Identify lead SNPs: lowest p-value per 500 kb window among genome-wide sig hits
    sig_hits <- gwasResults %>%
      filter(sig) %>%
      arrange(Chr, ChrPos)

    if (nrow(sig_hits) > 0) {
      # Greedy 500 kb locus clumping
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
          # Mark nearby SNPs on same chromosome as same locus
          same_chr  <- sig_hits$Chr == sig_hits$Chr[i]
          within_500kb <- abs(sig_hits$ChrPos - sig_hits$ChrPos[i]) <= 500000
          sig_hits$locus[same_chr & within_500kb & is.na(sig_hits$locus)] <- locus_id
        }
      }

      lead_snps <- sig_hits[lead_rows, ] %>%
        mutate(
          Chr_num = as.numeric(as.character(Chr)),
          ChrPos_num = as.numeric(ChrPos)
        ) %>%
        left_join(axiom_anno_df, by = c("Chr_num" = "Chromosome", "ChrPos_num" = "Physical Position")) %>%
        # Use gene name if available; fall back to chr:pos format for readability
        mutate(
          rsID_clean = paste0("chr", as.integer(Chr_num), ":", as.integer(ChrPos_num)),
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

# QQ plot (severity-style look)
my_qq_plot <- function(gwasResults) {
  pvector <- gwasResults %>%
    filter(PValue > 0 & PValue < 1 & !is.na(PValue) & !is.nan(PValue) & is.finite(PValue)) %>%
    pull(PValue)

  o <- -log10(sort(pvector, decreasing = FALSE))
  e <- -log10(ppoints(length(pvector)))

  tmp_plot <- as.data.frame(o) %>%
    cbind(as.data.frame(e)) %>%
    ggplot(aes(x = e, y = o)) +
    geom_point(colour = "#21908CFF", alpha = 0.6, size = 1.2) +
    xlab(expression(Expected ~ ~-log[10](italic(p)))) +
    ylab(expression(Observed ~ ~-log[10](italic(p)))) +
    geom_abline(colour = "#3B528BFF", linewidth = 1.0) +
    theme_classic(base_size = 14, base_family = "sans") +
    theme(
      axis.line = element_line(colour = "black", linewidth = 0.8),
      axis.text = element_text(colour = "black", size = 14),
      axis.title = element_text(size = 16),
      axis.ticks = element_line(linewidth = 0.8),
      axis.ticks.length = unit(0.2, "cm"),
      legend.position = "none"
    ) +
    scale_x_continuous(expand = expansion(mult = c(0.001, 0.05))) +
    scale_y_continuous(expand = expansion(mult = c(0.001, 0.05)))

  ggMarginal(tmp_plot, type = "histogram", bins = 50)
}

# lambda
my_lambda <- function(gwasResults) {
  gwasResults %>%
    select(PValue) %>%
    na.omit() %>%
    pull() %>%
    P_lambda()
}

# Read and validate warped results
read_warped_results <- function(file_path) {
  gwasResults <- read_tsv(file_path, show_col_types = FALSE) %>%
    mutate(
      Chr = as.numeric(Chr),
      ChrPos = as.numeric(ChrPos),
      PValue = as.numeric(PValue)
    )

  required_cols <- c("Chr", "ChrPos", "PValue")
  missing_cols <- setdiff(required_cols, colnames(gwasResults))
  if (length(missing_cols) > 0) {
    stop(paste("Missing required columns:", paste(missing_cols, collapse = ", ")))
  }

  gwasResults %>% filter(!is.na(PValue) & is.finite(PValue))
}

# Pull it all together
my_gwas_outputs <- function(file_path) {
  file_path <- normalizePath(file_path, winslash = "/", mustWork = FALSE)
  out_dir <- dirname(file_path)

  gwasResults <- read_warped_results(file_path)

  model_name <- basename(out_dir)  # e.g. "basic", "covar", "hba"
  tier_dir <- dirname(out_dir)
  maf_tier <- basename(tier_dir)  # e.g. "maf_05"
  out_stem <- paste0(maf_tier, "_", model_name, "_K0_ld")

  # Manhattan
  man_ggplot <- my_manhattan(gwasResults, p_cutoff)
  ggsave(
    filename = file.path(out_dir, paste0("manhattan_", out_stem, ".png")),
    plot = man_ggplot,
    dpi = 300,
    width = 18,
    height = 6,
    units = "cm",
    scale = 3.5
  )

  # QQ
  qq_ggplot <- my_qq_plot(gwasResults)
  ggsave(
    filename = file.path(out_dir, paste0("qq_", out_stem, ".png")),
    plot = qq_ggplot,
    dpi = 300
  )

  # Lambda
  my_lambda(gwasResults) %>%
    write.table(
      file.path(out_dir, paste0("lambda_", out_stem, ".txt")),
      col.names = FALSE,
      sep = "\t"
    )

  # Significant and suggestive tables
  gwasResults %>%
    filter(PValue < p_cutoff) %>%
    write.table(
      file.path(out_dir, paste0("sig_snps_", out_stem, ".txt")),
      quote = FALSE,
      row.names = FALSE,
      sep = "\t"
    )

  gwasResults %>%
    filter(PValue < p_cutoff_sug) %>%
    write.table(
      file.path(out_dir, paste0("sug_snps_", out_stem, ".txt")),
      quote = FALSE,
      row.names = FALSE,
      sep = "\t"
    )
}

# Current mode: run from a model output dir; also works if called from a parent dir
# with recursive discovery.
gwasResults_path_list <- list.files(pattern = "^gwas_results\\.feather$", recursive = TRUE, full.names = TRUE)

if (length(gwasResults_path_list) == 0) {
  stop("No gwas_results.feather files found in current directory tree.")
}

for (i in gwasResults_path_list) {
  my_gwas_outputs(i)
}
