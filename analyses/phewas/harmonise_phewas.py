#!/usr/bin/env python3
# ---------------------------------------------------------------------------
# harmonise_phewas.py — Merge per-source PheWAS lookup tables into one
# manuscript-ready harmonised TSV, per the schema in LOOKUP_AGENT_BRIEF.md:
#   query_variant  is_proxy(0/1)  proxy_of  r2  trait  ancestry
#   effect_allele  beta_or_OR  direction  pvalue  source
#
# Sources merged:
#   - opentargets_results.tsv  (Open Targets Platform v4)
#   - gwascatalog_results.tsv  (EBI GWAS Catalog REST)
#   - (PhenoScanner skipped — host unreachable, see phenoscanner_status.txt)
# ---------------------------------------------------------------------------
import pandas as pd, sys, os

OUT = "phewas_harmonised.tsv"
COLS = ["query_variant","is_proxy","proxy_of","r2","trait","ancestry",
        "effect_allele","beta_or_OR","direction","pvalue","source",
        "study_id","study_type","pmid"]

# Open Targets
ot = pd.read_csv("opentargets_results.tsv", sep="\t", dtype=str, keep_default_na=False)
ot_out = pd.DataFrame({
    "query_variant": ot["query_variant"],
    "is_proxy": ot["is_proxy"],
    "proxy_of": ot["proxy_of"],
    "r2": ot["r2"],
    "trait": ot["trait"],
    "ancestry": ot["ancestry"],
    "effect_allele": ot["effect_allele"],
    "beta_or_OR": ot["beta_or_OR"],
    "direction": ot["direction"],
    "pvalue": ot["pvalue"],
    "source": "OpenTargets:" + ot["study_type"].fillna(""),
    "study_id": ot["study_id"],
    "study_type": ot["study_type"],
    "pmid": ot["pmid"],
})

# GWAS Catalog
gc = pd.read_csv("gwascatalog_results.tsv", sep="\t", dtype=str, keep_default_na=False)
# GWAS Catalog risk_allele looks like "rs1234-T"; split out the allele
def split_allele(s):
    if not s or "-" not in s: return ""
    return s.rsplit("-", 1)[-1]
def direction(beta):
    try:
        b = float(beta)
        return "+" if b > 0 else ("-" if b < 0 else "")
    except: return ""

gc_out = pd.DataFrame({
    "query_variant": gc["lead_rsID"],
    "is_proxy": "0",
    "proxy_of": "",
    "r2": "",
    "trait": gc["trait"],
    "ancestry": "",  # GWAS Catalog REST doesn't return ancestry on this projection
    "effect_allele": gc["risk_allele"].apply(split_allele),
    "beta_or_OR": gc.apply(lambda r: r["OR_per_copy"] or r["beta"], axis=1),
    "direction": gc["beta"].apply(direction),
    "pvalue": gc["pvalue"],
    "source": "GWASCatalog",
    "study_id": "",
    "study_type": "gwas",
    "pmid": "",
})

merged = pd.concat([ot_out, gc_out], ignore_index=True)[COLS]

# Sort: leads first, then by query_variant, then by pvalue ascending
def pnum(s):
    try:
        if not s: return 1.0
        return float(s)
    except: return 1.0
merged["_pnum"] = merged["pvalue"].apply(pnum)
merged = merged.sort_values(by=["is_proxy","query_variant","_pnum"]).drop(columns="_pnum")

merged.to_csv(OUT, sep="\t", index=False)
print(f"Wrote {OUT}: {len(merged)} rows ({(merged['source']=='GWASCatalog').sum()} GWAS Catalog, "
      f"{(merged['source'].str.startswith('OpenTargets')).sum()} Open Targets)")

# Per-lead coverage summary
print("\n## Per-lead coverage (rows from each source):")
leads = open("leads_rsid.txt").read().split()
leads = [x for x in leads if x.startswith("rs")]
summary = []
for rs in leads:
    n_ot = int(((merged["query_variant"]==rs) & (merged["source"].str.startswith("OpenTargets"))).sum())
    n_ot_g = int(((merged["query_variant"]==rs) & (merged["source"]=="OpenTargets:gwas")).sum())
    n_ot_q = n_ot - n_ot_g
    n_gc = int(((merged["query_variant"]==rs) & (merged["source"]=="GWASCatalog")).sum())
    # proxy contribution
    n_proxy_ot = int(((merged["proxy_of"]==rs) & (merged["source"].str.startswith("OpenTargets"))).sum())
    summary.append((rs, n_ot_g, n_ot_q, n_gc, n_proxy_ot))
sdf = pd.DataFrame(summary, columns=["rsID","OT_gwas","OT_qtl","GWAScat","via_proxies(OT)"])
sdf.to_csv("phewas_per_lead_coverage.tsv", sep="\t", index=False)
print(sdf.to_string(index=False))
print(f"\nWrote phewas_per_lead_coverage.tsv")
