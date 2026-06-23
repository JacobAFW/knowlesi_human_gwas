#!/usr/bin/env python3
# ---------------------------------------------------------------------------
# lookup_gwascatalog.py  — PheWAS lookup of the 57 leads via the GWAS Catalog
# REST API (rsID-keyed, stable, no key needed). Run locally (needs internet).
# GWAS Catalog only holds genome-wide-significant *published* hits, so expect
# sparse returns for novel low-freq leads — it's the high-confidence layer.
# Proxies aren't queried here (catalog is rsID-keyed and our in-sample proxies
# are chr:pos IDs); PhenoScanner covers proxy expansion.
# ---------------------------------------------------------------------------
import urllib.request, json, csv, time, sys

BASE = "https://www.ebi.ac.uk/gwas/rest/api/singleNucleotidePolymorphisms/{}/associations?projection=associationBySnp"

def fetch(rsid):
    try:
        req = urllib.request.Request(BASE.format(rsid), headers={"Accept": "application/json"})
        with urllib.request.urlopen(req, timeout=30) as r:
            return json.load(r)
    except Exception as e:
        sys.stderr.write(f"  {rsid}: {e}\n"); return {}

rsids = [x.strip() for x in open("leads_rsid.txt") if x.startswith("rs")]
rows = []
for i, rs in enumerate(sorted(set(rsids)), 1):
    d = fetch(rs)
    for a in d.get("_embedded", {}).get("associations", []):
        traits = "; ".join(t.get("trait", "") for t in a.get("efoTraits", []))
        loci = a.get("loci", [{}])
        risk = loci[0].get("strongestRiskAlleles", [{}])[0].get("riskAlleleName", "") if loci else ""
        rows.append([rs, traits, a.get("pvalue", ""), a.get("orPerCopyNum", ""),
                     a.get("betaNum", ""), a.get("betaUnit", ""), risk])
    if i % 10 == 0: sys.stderr.write(f"  {i}/{len(set(rsids))}\n")
    time.sleep(0.2)

with open("gwascatalog_results.tsv", "w", newline="") as f:
    w = csv.writer(f, delimiter="\t")
    w.writerow(["lead_rsID", "trait", "pvalue", "OR_per_copy", "beta", "beta_unit", "risk_allele"])
    w.writerows(rows)
print(f"Wrote gwascatalog_results.tsv ({len(rows)} association rows for {len(set(rsids))} leads)")
