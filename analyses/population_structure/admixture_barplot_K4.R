#!/usr/bin/env Rscript
# ============================================================================
# admixture_barplot_K4.R
# Stacked ADMIXTURE (K=4) ancestry barplot for the supplement of the
# Westaway et al. P. knowlesi human GWAS. Styled to match Figure 1 c,d PCA
# panels (theme_bw base_size 11, viridis inferno begin=0.2 end=0.9).
# ============================================================================

suppressPackageStartupMessages({
    library(tidyverse)
    library(scales)
    library(combinat)
})

Q_PATH       <- "/path/to/Human_GWAS/Figures/admixture/hw_maf_ld.4.Q"
CLUSTERS_TSV <- "/path/to/Human_GWAS/Figures/Figure_1_&_ass_analyses/map/admix_clusters_k4.tsv"
OUT_PNG      <- "/path/to/Human_GWAS/Figures/admixture/admixture_barplot_K4.png"
OUT_PDF      <- "/path/to/Human_GWAS/Figures/admixture/admixture_barplot_K4.pdf"

# ---- 1. read .Q (row order = .fam order) --------------------------------
Q <- as.matrix(read.table(Q_PATH, header = FALSE))
colnames(Q) <- paste0("V", 1:4)
stopifnot(nrow(Q) == 2156, ncol(Q) == 4)

clusters <- read_tsv(CLUSTERS_TSV, show_col_types = FALSE)
stopifnot(nrow(clusters) == nrow(Q))
stopifnot(all(c("Sample", "Cluster") %in% names(clusters)))
stopifnot(all(clusters$Cluster %in% c("K1", "K2", "K3", "K4")))

# ---- 2. establish .Q column -> K mapping --------------------------------
# The hw_maf_ld.fam is not on disk locally, so we can't attach per-sample IDs
# to each .Q row directly. However, admix_clusters_k4.tsv contains the hard
# cluster call for every one of the 2,156 samples (in a *different* order
# from the .fam / .Q). Because those hard calls are themselves argmax(.Q),
# the *marginal counts* of Cluster in the .tsv are the same integer tuple as
# the argmax-column counts of the .Q. That uniquely identifies the column ->
# K permutation with no ambiguity.
argmax_col <- max.col(Q, ties.method = "first")   # 1..4
q_marg <- as.integer(table(factor(argmax_col, levels = 1:4)))
t_marg <- as.integer(table(factor(clusters$Cluster, levels = c("K1","K2","K3","K4"))))
cat("Argmax-column counts in .Q :", q_marg, "\n")
cat("Cluster label counts in .tsv:", t_marg, "\n")

# Find the unique permutation mapping .Q columns to K labels such that
# q_marg[i] == t_marg[perm[i]] for all i.
perm_candidates <- gtools_perms <- do.call(rbind, combinat::permn(1:4))
match_perm <- perm_candidates[apply(perm_candidates, 1,
    function(p) all(q_marg == t_marg[p])), , drop = FALSE]
if (nrow(match_perm) != 1)
    stop("Marginal-count matching between .Q argmax and .tsv Cluster is not unique — cannot proceed without the .fam.")
col_to_k <- setNames(paste0("K", match_perm[1, ]), as.character(1:4))
cat("Unique column -> K mapping:\n"); print(col_to_k)

# Per-row cluster assignment derived from .Q argmax (equivalent to the .tsv
# hard call by construction, just without the identity link to a Sample).
assigned_k <- col_to_k[as.character(argmax_col)]
cat(sprintf("Per-K counts from argmax(.Q) mapping: %s\n",
    paste(sprintf("%s=%d", names(table(assigned_k)), as.integer(table(assigned_k))),
          collapse = ", ")))

# Relabel .Q columns to K1..K4 (col_to_k is indexed 1..4)
Q_labelled <- Q
colnames(Q_labelled) <- unname(col_to_k[as.character(1:4)])
Q_labelled <- Q_labelled[, c("K1", "K2", "K3", "K4")]

# ---- 3. per-individual data + ordering ---------------------------------
ind_df <- as_tibble(Q_labelled) %>%
    mutate(assigned = assigned_k,
           id = row_number())

# Order individuals: by assigned cluster K1..K4, then within each by the
# assigned cluster's own proportion, descending (standard structure ordering).
order_df <- ind_df %>%
    rowwise() %>%
    mutate(own_prop = c(K1 = K1, K2 = K2, K3 = K3, K4 = K4)[[assigned]]) %>%
    ungroup() %>%
    mutate(assigned = factor(assigned, levels = c("K1", "K2", "K3", "K4"))) %>%
    arrange(assigned, desc(own_prop)) %>%
    mutate(x = row_number())

# ---- 4. long format for stacked bars -----------------------------------
long_df <- order_df %>%
    select(x, assigned, K1, K2, K3, K4) %>%
    pivot_longer(cols = c(K1, K2, K3, K4),
                 names_to = "component", values_to = "prop") %>%
    mutate(component = factor(component, levels = c("K1", "K2", "K3", "K4")))

# Thin white cluster separators: draw vertical lines between assigned groups.
sep_x <- order_df %>%
    group_by(assigned) %>%
    summarise(max_x = max(x), .groups = "drop") %>%
    slice_head(n = 3) %>%    # separators between groups, not after the last
    pull(max_x)
# Vertical position for the K1..K4 group labels along the top
group_mid <- order_df %>%
    group_by(assigned) %>%
    summarise(mid = mean(range(x)), n = n(), .groups = "drop")

# ---- 5. plot -----------------------------------------------------------
# Style matches figure1_analyses.R PCA panels:
#   theme_bw(base_size = 11), panel.grid = element_blank(),
#   legend.position = "bottom",
#   scale_*_viridis_d(option = "inferno", begin = 0.2, end = 0.9)
n_ind <- nrow(order_df)
p <- ggplot(long_df, aes(x = x, y = prop, fill = component)) +
    geom_col(width = 1) +
    geom_vline(xintercept = sep_x + 0.5, colour = "white", linewidth = 0.4) +
    # Manual axis segments so the y-axis line stops at the top of the bars
    # (y = 1) rather than extending up to the K-label strip at y = 1.04.
    annotate("segment", x = 0.5, xend = 0.5, y = 0, yend = 1,
             colour = "black", linewidth = 0.4) +
    annotate("segment", x = 0.5, xend = n_ind + 0.5, y = 0, yend = 0,
             colour = "black", linewidth = 0.4) +
    geom_text(data = group_mid,
              aes(x = mid, y = 1.04, label = assigned),
              inherit.aes = FALSE,
              size = 3.2, fontface = "bold") +
    scale_fill_viridis_d(name = "ADMIXTURE cluster",
                         option = "inferno",
                         begin = 0.2, end = 0.9) +
    scale_x_continuous(expand = expansion(mult = c(0, 0)),
                       breaks = NULL, name = NULL) +
    scale_y_continuous(expand = expansion(mult = c(0, 0.06)),
                       limits = c(0, 1.08), breaks = seq(0, 1, 0.25),
                       name = "Ancestry proportion") +
    coord_cartesian(clip = "off") +
    theme_bw(base_size = 11) +
    theme(panel.grid = element_blank(),
          panel.border = element_blank(),
          axis.line = element_blank(),
          axis.ticks.x = element_blank(),
          legend.position = "bottom",
          legend.key.size = unit(0.6, "lines"))

# ---- 6. export at Fig 1 panel resolution (dpi=300); wider aspect for 2,156 bars
ggsave(OUT_PNG, p, width = 12, height = 4, dpi = 300)
ggsave(OUT_PDF, p, width = 12, height = 4)

# ---- 7. report ---------------------------------------------------------
cat("\nWritten:\n  ", OUT_PNG, "\n  ", OUT_PDF, "\n", sep = "")

# Map K -> hex colour (viridis inferno begin=0.2 end=0.9, n=4)
cols <- viridis_pal(option = "inferno", begin = 0.2, end = 0.9)(4)
cat("\nK -> colour mapping:\n")
print(tibble(K = paste0("K", 1:4), hex = cols))
