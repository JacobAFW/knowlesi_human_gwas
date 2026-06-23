#!/usr/bin/env python3
# ---------------------------------------------------------------------------
# lookup_opentargets.py — Open Targets Platform GraphQL (v4) broad-layer
# variant→trait lookup for 57 host-GWAS leads + in-sample EAS proxies (r2>=0.8).
# Schema is the post-2025-07 unified Platform (variant / study / credibleSet).
#
# Resolution strategy per query variant:
#   1. If rsID is available → `search(queryString=rsid, entityNames=["variant"])`,
#      filter hits whose id matches expected `chr_pos_*`. Resolves OT's
#      canonical REF/ALT orientation (which is dbSNP-anchored, NOT array A/B).
#   2. Else (proxy IDs of form chr:pos:A1:A2) try the variantId in both
#      orientations (chr_pos_A2_A1 and chr_pos_A1_A2) directly.
#
# Output: opentargets_results.tsv with harmonised PheWAS schema, plus
# opentargets_missed.tsv listing queries with no OT data or no credible sets.
# ---------------------------------------------------------------------------
import urllib.request, urllib.error, json, time, sys, csv
import pandas as pd

API = "https://api.platform.opentargets.org/api/v4/graphql"
LEADS_XLSX = "PheWAS_input_variants.xlsx"
PROXIES_TSV = "phewas_proxies_insample.tsv"
OUT = "opentargets_results.tsv"
MISS = "opentargets_missed.tsv"

Q_SEARCH = """
query S($q: String!) {
  search(queryString: $q, entityNames: ["variant"]) {
    hits { id name entity }
  }
}
"""

Q_VARIANT = """
query V($vid: String!) {
  variant(variantId: $vid) {
    id
    rsIds
    chromosome
    position
    referenceAllele
    alternateAllele
    credibleSets(page: {index: 0, size: 200}) {
      count
      rows {
        studyLocusId
        studyId
        studyType
        beta
        standardError
        pValueMantissa
        pValueExponent
        effectAlleleFrequencyFromSource
        finemappingMethod
        confidence
        study {
          id studyType traitFromSource traitFromSourceMappedIds
          publicationFirstAuthor publicationDate pubmedId
          nCases nControls nSamples
          discoverySamples { sampleSize ancestry }
          diseases { id name }
          target { id approvedSymbol }
          biosample { biosampleId biosampleName }
        }
      }
    }
  }
}
"""

def post(query, variables=None, retries=4, timeout=120):
    body = json.dumps({"query": query, "variables": variables or {}}).encode()
    last = None
    for attempt in range(1, retries + 1):
        try:
            req = urllib.request.Request(API, data=body,
                headers={"Content-Type": "application/json", "Accept": "application/json"})
            with urllib.request.urlopen(req, timeout=timeout) as r:
                d = json.loads(r.read().decode())
            if "errors" in d:
                # Schema/validation errors — don't retry
                if any("Cannot query field" in str(e) or "Validation error" in str(e)
                       for e in d.get("errors") or []):
                    return d
                last = d["errors"]
            return d
        except (urllib.error.URLError, urllib.error.HTTPError, TimeoutError, OSError) as e:
            last = str(e)
            wait = 2 ** attempt
            sys.stderr.write(f"    GraphQL attempt {attempt} failed: {e}; sleep {wait}s\n")
            time.sleep(wait)
    sys.stderr.write(f"  GIVING UP: {last}\n")
    return None

def resolve_variant_ids(q):
    """Return list of OT variantIds to try for this query."""
    rsid = q["rsid"]
    chrom = q["chrom"]
    pos = q["pos"]
    refalt = q.get("refalt")   # tuple (ref, alt) — may be None for proxies
    ids = []
    # 1) rsID-based search (preferred — uses OT canonical orientation)
    if rsid and rsid.startswith("rs"):
        d = post(Q_SEARCH, {"q": rsid})
        if d and (d.get("data") or {}).get("search"):
            for h in d["data"]["search"]["hits"]:
                vid = h.get("id") or ""
                # only keep hits at the expected position
                parts = vid.split("_")
                if len(parts) >= 2 and parts[0] == str(chrom) and parts[1] == str(pos):
                    if vid not in ids:
                        ids.append(vid)
    # 2) Direct variantId attempt(s) with both orientations
    if refalt:
        a, b = refalt
        for vid in (f"{chrom}_{pos}_{a}_{b}", f"{chrom}_{pos}_{b}_{a}"):
            if vid not in ids:
                ids.append(vid)
    return ids

def build_query_set():
    iv = pd.read_excel(LEADS_XLSX, sheet_name="Input_variants")
    queries = []
    for _, r in iv.iterrows():
        rsid = r["rsID"]
        chrom = str(int(r["Chr"])) if pd.notna(r["Chr"]) else None
        pos = int(r["Pos_GRCh38"]) if pd.notna(r["Pos_GRCh38"]) else None
        ref = str(r.get("Ref") or "").strip()
        alt = str(r.get("Alt") or "").strip()
        refalt = (ref, alt) if ref and alt and ref != "nan" and alt != "nan" else None
        queries.append({
            "query_variant": rsid, "rsid": rsid, "chrom": chrom, "pos": pos,
            "refalt": refalt, "is_proxy": 0, "proxy_of": "", "r2": "",
        })

    px = pd.read_csv(PROXIES_TSV, sep="\t")
    px = px[px["r2"] >= 0.8].copy()
    for _, r in px.iterrows():
        pid = str(r["proxy_id"])
        chrom = str(int(r["proxy_chr"]))
        pos = int(r["proxy_pos"])
        a1 = str(r["proxy_A1"]); a2 = str(r["proxy_A2"])
        if pid.startswith("rs"):
            rsid = pid
        else:
            rsid = None
        queries.append({
            "query_variant": pid, "rsid": rsid, "chrom": chrom, "pos": pos,
            "refalt": (a2, a1),   # best-guess REF=A2, ALT=A1 (plink LD)
            "is_proxy": 1, "proxy_of": str(r["lead_rsID"]), "r2": float(r["r2"]),
        })

    # Deduplicate
    seen = set(); out = []
    for q in queries:
        key = (q["query_variant"], q["is_proxy"], q["proxy_of"])
        if key in seen: continue
        seen.add(key); out.append(q)
    return out

def fmt_p(m, e):
    if m is None or e is None: return ""
    try: return f"{float(m):.3g}e{int(e)}"
    except Exception: return f"{m}e{e}"

def anc(samples):
    if not samples: return ""
    return "|".join(
        f"{(s.get('ancestry') or '').strip()}(n={s.get('sampleSize') or '?'})"
        for s in samples if s
    )

def main():
    qs = build_query_set()
    n_lead = sum(1 for q in qs if q["is_proxy"]==0)
    n_prx  = sum(1 for q in qs if q["is_proxy"]==1)
    sys.stderr.write(f"Total queries: {len(qs)} ({n_lead} leads, {n_prx} proxies r2>=0.8)\n")

    cols = ["query_variant","is_proxy","proxy_of","r2","trait","trait_efo","ancestry",
            "effect_allele","beta_or_OR","direction","pvalue","study_id","study_type",
            "pmid","first_author","date","n_cases","n_controls","n_samples",
            "qtl_target","biosample","finemapping","confidence","variant_id","source"]
    rows_out = []
    missed = []
    resolved_cache = {}   # variantId -> response

    for i, q in enumerate(qs, 1):
        vids = resolve_variant_ids(q)
        if not vids:
            missed.append({"query_variant": q["query_variant"], "is_proxy": q["is_proxy"],
                           "proxy_of": q["proxy_of"], "r2": q["r2"],
                           "reason": "no_variantId_resolved"})
            continue
        any_data = False
        for vid in vids:
            if vid in resolved_cache:
                d = resolved_cache[vid]
            else:
                d = post(Q_VARIANT, {"vid": vid})
                resolved_cache[vid] = d
                time.sleep(0.12)
            if not d or (d.get("data") or {}).get("variant") is None:
                continue
            var = d["data"]["variant"]
            cs_rows = (var.get("credibleSets") or {}).get("rows") or []
            if not cs_rows:
                # variant in OT but no credible-set entries
                continue
            any_data = True
            eff_allele = var.get("alternateAllele") or ""
            for cs in cs_rows:
                st = cs.get("study") or {}
                diseases = st.get("diseases") or []
                trait_name = (st.get("traitFromSource") or "") \
                             or (diseases[0]["name"] if diseases else "")
                trait_efo = ";".join(dd.get("id","") for dd in diseases) \
                            if diseases else ";".join(st.get("traitFromSourceMappedIds") or [])
                beta = cs.get("beta")
                direction = ("+" if isinstance(beta,(int,float)) and beta > 0
                             else "-" if isinstance(beta,(int,float)) and beta < 0
                             else "")
                rows_out.append({
                    "query_variant": q["query_variant"],
                    "is_proxy": q["is_proxy"],
                    "proxy_of": q["proxy_of"],
                    "r2": q["r2"],
                    "trait": trait_name,
                    "trait_efo": trait_efo,
                    "ancestry": anc(st.get("discoverySamples")),
                    "effect_allele": eff_allele,
                    "beta_or_OR": "" if beta is None else beta,
                    "direction": direction,
                    "pvalue": fmt_p(cs.get("pValueMantissa"), cs.get("pValueExponent")),
                    "study_id": st.get("id") or cs.get("studyId") or "",
                    "study_type": st.get("studyType") or cs.get("studyType") or "",
                    "pmid": st.get("pubmedId") or "",
                    "first_author": st.get("publicationFirstAuthor") or "",
                    "date": st.get("publicationDate") or "",
                    "n_cases": st.get("nCases") if st.get("nCases") is not None else "",
                    "n_controls": st.get("nControls") if st.get("nControls") is not None else "",
                    "n_samples": st.get("nSamples") if st.get("nSamples") is not None else "",
                    "qtl_target": (st.get("target") or {}).get("approvedSymbol") or "",
                    "biosample": (st.get("biosample") or {}).get("biosampleName") or "",
                    "finemapping": cs.get("finemappingMethod") or "",
                    "confidence": cs.get("confidence") or "",
                    "variant_id": var.get("id") or vid,
                    "source": "OpenTargets_Platform_v4",
                })
            break  # one variantId per query is enough
        if not any_data:
            missed.append({"query_variant": q["query_variant"], "is_proxy": q["is_proxy"],
                           "proxy_of": q["proxy_of"], "r2": q["r2"],
                           "reason": f"no_OT_data ({';'.join(vids)})"})
        if i % 25 == 0:
            sys.stderr.write(f"  progress: {i}/{len(qs)}; {len(rows_out)} rows; cache {len(resolved_cache)}\n")

    with open(OUT, "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=cols, delimiter="\t", extrasaction="ignore")
        w.writeheader()
        for r in rows_out: w.writerow(r)
    sys.stderr.write(f"Wrote {OUT}: {len(rows_out)} rows\n")

    with open(MISS, "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=["query_variant","is_proxy","proxy_of","r2","reason"],
                           delimiter="\t", extrasaction="ignore")
        w.writeheader()
        for m in missed: w.writerow(m)
    sys.stderr.write(f"Wrote {MISS}: {len(missed)} unresolved/no-data queries\n")

if __name__ == "__main__":
    main()
