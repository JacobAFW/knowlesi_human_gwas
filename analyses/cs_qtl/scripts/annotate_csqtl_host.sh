#!/bin/bash
#
# Annotate cs-QTL host SNPs via bcftools + recommended_annotated.vcf.gz
# ---------------------------------------------------------------------
# For each host SNP appearing in either:
#   - Scan A leads as the host anchor (after stripping _<allele>), or
#   - Scan B leads as the host hit (column SNP, .bim format)
# pull its annotation line from the canonical Axiom annotation VCF.
#
# Mirror of the pattern used in imputation_1000G.Rmd "Get gene annotations
# from annotated VCF" — uses bcftools view + grep on the SNP ID list.
#
# Run from Gadi where the annotation VCF lives.
#
# Inputs (assume present on Gadi at canonical paths or via env vars):
#   CSQTL_DIR_A — host_anchored output directory (for host_anchored_sig_clumped_leads.tsv)
#   CSQTL_DIR_B — parasite_anchored output directory (for parasite_anchored_sig_clumped_leads.tsv)
#   ANNO_VCF   — recommended_annotated.vcf.gz path
#
# Output (in the working dir where you run this):
#   csqtl_host_snps_to_annotate.txt  — list of host SNP IDs (deduped) sent to bcftools
#   csqtl_host_annotation.txt        — annotated VCF lines for those SNPs

set -euo pipefail

# Defaults — override via env if needed
: "${CSQTL_DIR_A:=/g/data/pq84/malaria/Parasite_and_human_genetic_risk_factors_for_Pk_malaria/human_genomics/axiom_array/outdir/analyses/cs_qtl/host_anchored}"
: "${CSQTL_DIR_B:=/g/data/pq84/malaria/Parasite_and_human_genetic_risk_factors_for_Pk_malaria/human_genomics/axiom_array/outdir/analyses/cs_qtl/parasite_anchored}"
: "${ANNO_VCF:=/g/data/pq84/malaria/Parasite_and_human_genetic_risk_factors_for_Pk_malaria/human_genomics/axiom_array/outdir/export/reccommended_annotated.vcf.gz}"
: "${OUT_DIR:=/g/data/pq84/malaria/Parasite_and_human_genetic_risk_factors_for_Pk_malaria/human_genomics/axiom_array/outdir/analyses/cs_qtl}"
mkdir -p "$OUT_DIR"

echo "Using:"
echo "  CSQTL_DIR_A = $CSQTL_DIR_A"
echo "  CSQTL_DIR_B = $CSQTL_DIR_B"
echo "  ANNO_VCF    = $ANNO_VCF"
echo "  OUT_DIR     = $OUT_DIR"

# ---- Collect host SNP IDs from both scans' leads --------------------------
# Scan A: column `anchor` is rsID + _<counted_allele>; strip the suffix.
# Scan B: column `SNP` (column index 2) is already the .bim host SNP ID.

awk -F'\t' '
  NR == 1 { for (i = 1; i <= NF; i++) h[$i] = i; next }
  { a = $h["anchor"]; sub(/_[ACGT]$/, "", a); print a }
' "$CSQTL_DIR_A/host_anchored_sig_clumped_leads.tsv" \
  > "$OUT_DIR/_tmp_scan_a_host_ids.txt"

awk -F'\t' '
  NR == 1 { for (i = 1; i <= NF; i++) h[$i] = i; next }
  { print $h["SNP"] }
' "$CSQTL_DIR_B/parasite_anchored_sig_clumped_leads.tsv" \
  > "$OUT_DIR/_tmp_scan_b_host_ids.txt"

# Union and dedupe
cat "$OUT_DIR/_tmp_scan_a_host_ids.txt" "$OUT_DIR/_tmp_scan_b_host_ids.txt" |
  sort -u > "$OUT_DIR/csqtl_host_snps_to_annotate.txt"

n=$(wc -l < "$OUT_DIR/csqtl_host_snps_to_annotate.txt")
echo "Unique host SNP IDs to annotate: $n"

rm -f "$OUT_DIR/_tmp_scan_a_host_ids.txt" "$OUT_DIR/_tmp_scan_b_host_ids.txt"

# ---- Pull annotation VCF lines for those SNPs -----------------------------
# Strip quotes (mirrors imputation_1000G.Rmd recipe) and grep against the
# decompressed annotation VCF. -f file means "any line containing any of
# these patterns" — IDs sit in VCF column 3 so this is robust.
sed -i 's/"//g' "$OUT_DIR/csqtl_host_snps_to_annotate.txt"

echo "Streaming bcftools view + grep -f ... (this can take a few minutes)"
bcftools view "$ANNO_VCF" \
  | grep -F -f "$OUT_DIR/csqtl_host_snps_to_annotate.txt" \
  > "$OUT_DIR/csqtl_host_annotation.txt"

matched=$(wc -l < "$OUT_DIR/csqtl_host_annotation.txt")
echo "Annotation lines pulled: $matched"
echo ""
echo "Outputs:"
echo "  $OUT_DIR/csqtl_host_snps_to_annotate.txt   (input ID list, $n SNPs)"
echo "  $OUT_DIR/csqtl_host_annotation.txt          (annotated VCF lines, $matched rows)"
echo ""
echo "Next: parse the INFO field of csqtl_host_annotation.txt for gene/consequence."
echo "Convenience parser invoked via annotate_csqtl_merge.R."
