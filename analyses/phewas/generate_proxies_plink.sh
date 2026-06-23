#!/usr/bin/env bash
# ===========================================================================
# generate_proxies_plink.sh   — run on Gadi (where 1000G + cohort live)
#
# Generates LD proxies (r2 > 0.8, +/-500 kb) for the PheWAS lead/suggestive
# variants, using PLINK 1.9. Three reference modes; run the ones you want.
#
# Cohort = Sabah / Austronesian. Rationale:
#   - 1000G EAS  -> target-matched LD for East-Asian biobank lookups (BBJ, Pan-UKBB EAS)
#   - 1000G EUR  -> target-matched LD for European resources (FinnGen, Vanderbilt)
#   - in-sample  -> your own population's LD; use to CONFIRM key proxies hold
#                   (Bornean LD is not represented in any 1000G subpopulation)
# Most defensible proxy = one that survives in BOTH a target panel AND in-sample.
#
# Inputs in this folder: leads_rsid.txt, leads_positions.tsv
# ===========================================================================
set -euo pipefail

LEADS_RSID="leads_rsid.txt"          # rsID per line (for rsID-keyed panels)
WIN_KB=500
R2=0.8
PLINK=plink                          # or module load plink/1.9

# ---- EDIT THESE PATHS (Gadi) ----------------------------------------------
PANEL_1000G="/g/data/pq84/.../1000G_GRCh38_plink"   # 1000G phase3 GRCh38 in PLINK bed/bim/fam
SAMPLE_POP="/g/data/pq84/.../igsr_samples.tsv"        # IGSR sample->population map (col: sample, pop, super_pop)
COHORT_BFILE="/g/data/pq84/.../host_imputed_full"     # your FULL imputed GWAS cohort (bed/bim/fam)
# IDs in COHORT are CHROM:POS:REF:ALT — see step C for matching
# ---------------------------------------------------------------------------

mkdir -p proxies_out

run_panel () {  # $1 = super_pop (EAS/EUR)
  local SP=$1
  awk -v sp="$SP" 'NR>1 && $3==sp {print $1, $1}' "$SAMPLE_POP" > proxies_out/${SP}.keep
  echo ">> ${SP}: $(wc -l < proxies_out/${SP}.keep) samples"
  $PLINK --bfile "$PANEL_1000G" \
         --keep proxies_out/${SP}.keep \
         --r2 --ld-snp-list "$LEADS_RSID" \
         --ld-window-kb $WIN_KB --ld-window 99999 --ld-window-r2 $R2 \
         --out proxies_out/proxies_${SP}
  # tidy: lead, proxy, r2, panel
  awk 'NR>1{print $3"\t"$6"\t"$7"\t1000G_'"$SP"'"}' proxies_out/proxies_${SP}.ld \
      > proxies_out/proxies_${SP}.tsv
}

# ---- A) target-matched 1000G panels ----
run_panel EAS
run_panel EUR

# ---- B) optional: keep only SE-Asian-weighted subpops (KHV Vietnamese + CDX Dai) ----
# awk 'NR>1 && ($2=="KHV"||$2=="CDX") {print $1,$1}' "$SAMPLE_POP" > proxies_out/SEA.keep
# $PLINK --bfile "$PANEL_1000G" --keep proxies_out/SEA.keep --r2 --ld-snp-list "$LEADS_RSID" \
#        --ld-window-kb $WIN_KB --ld-window 99999 --ld-window-r2 $R2 --out proxies_out/proxies_SEA

# ---- C) in-sample LD (your full imputed cohort) ----
# Cohort IDs are CHROM:POS:REF:ALT, so build a lead list in that ID space by position:
#   join leads_positions.tsv to your cohort .bim on chr+pos, emit the cohort variant IDs.
awk 'NR>1{print $2"\t"$3}' leads_positions.tsv | sort -k1,1 -k2,2n > proxies_out/lead_chrpos.txt
awk 'NR==FNR{key[$1":"$2]=1; next} ($1":"$4 in key){print $2}' \
    proxies_out/lead_chrpos.txt "${COHORT_BFILE}.bim" > proxies_out/leads_cohortIDs.txt
echo ">> matched $(wc -l < proxies_out/leads_cohortIDs.txt) leads in cohort by chr:pos"
$PLINK --bfile "$COHORT_BFILE" \
       --r2 --ld-snp-list proxies_out/leads_cohortIDs.txt \
       --ld-window-kb $WIN_KB --ld-window 99999 --ld-window-r2 $R2 \
       --out proxies_out/proxies_insample
awk 'NR>1{print $3"\t"$6"\t"$7"\tin_sample"}' proxies_out/proxies_insample.ld \
    > proxies_out/proxies_insample.tsv

# ---- combine ----
cat proxies_out/proxies_*.tsv > proxies_out/proxies_all.tsv
echo "lead_id  proxy_id  r2  source" | tr ' ' '\t' > proxies_out/header.txt
echo ">> done. send back: proxies_out/proxies_all.tsv"
