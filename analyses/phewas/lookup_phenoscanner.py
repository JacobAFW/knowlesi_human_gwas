#!/usr/bin/env python3
# ---------------------------------------------------------------------------
# lookup_phenoscanner.py — PheWAS broad-layer lookup via PhenoScanner V2 API.
# Direct HTTP (https) with batches of 10, 5x retry+backoff, EAS proxies r2>=0.8,
# across GWAS / eQTL / pQTL catalogues. Writes:
#   phenoscanner_results.tsv  — variant → trait associations (all catalogues)
#   phenoscanner_snps.tsv     — variant annotation table
# ---------------------------------------------------------------------------
import urllib.request, urllib.parse, urllib.error, json, csv, time, sys, ssl

API = "https://www.phenoscanner.medschl.cam.ac.uk/api/"
RSID_FILE = "leads_rsid.txt"
BATCH = 10
TIMEOUT = 180
RETRIES = 5
CATALOGUES = ["GWAS", "eQTL", "pQTL"]
PROXIES = "EAS"
R2 = 0.8
PVAL = "1e-5"
BUILD = 38  # leads_positions.tsv is GRCh38

ctx = ssl.create_default_context()
# PhenoScanner cert sometimes flaky — keep verification but allow legacy ciphers
ctx.set_ciphers("DEFAULT@SECLEVEL=1")

def fetch_batch(rsids, catalogue):
    params = {
        "snpquery": "+".join(rsids),
        "catalogue": catalogue,
        "p": PVAL,
        "proxies": PROXIES,
        "r2": str(R2),
        "build": str(BUILD),
    }
    # encode but keep '+' as a literal separator (PhenoScanner expects '+'-joined)
    qs = "&".join(
        f"{k}={urllib.parse.quote(v, safe='+')}" for k, v in params.items()
    )
    url = API + "?" + qs
    last_err = None
    for attempt in range(1, RETRIES + 1):
        try:
            req = urllib.request.Request(url, headers={"Accept": "application/json"})
            with urllib.request.urlopen(req, timeout=TIMEOUT, context=ctx) as r:
                txt = r.read().decode("utf-8", errors="replace")
            try:
                return json.loads(txt)
            except json.JSONDecodeError as je:
                last_err = f"JSON decode: {je}; first 200 chars: {txt[:200]!r}"
        except (urllib.error.URLError, urllib.error.HTTPError, TimeoutError, OSError) as e:
            last_err = str(e)
        wait = min(60, 2 ** attempt + attempt * 3)
        sys.stderr.write(f"    attempt {attempt}/{RETRIES} failed ({last_err}); sleep {wait}s\n")
        time.sleep(wait)
    sys.stderr.write(f"  GIVING UP on batch (cat={catalogue}): {rsids[0]}..{rsids[-1]} : {last_err}\n")
    return None

def chunks(seq, n):
    for i in range(0, len(seq), n):
        yield seq[i:i + n]

def main():
    rsids = [x.strip() for x in open(RSID_FILE) if x.startswith("rs")]
    rsids = sorted(set(rsids))
    sys.stderr.write(f"Querying {len(rsids)} leads in batches of {BATCH} across {CATALOGUES}\n")

    all_results = []   # list of (catalogue, dict_row)
    all_snps = []      # list of dict_row (variant annotation)
    seen_snp_keys = set()

    for cat in CATALOGUES:
        sys.stderr.write(f"=== catalogue = {cat} ===\n")
        for bi, batch in enumerate(chunks(rsids, BATCH), 1):
            sys.stderr.write(f"  batch {bi}: {batch[0]}..{batch[-1]}\n")
            data = fetch_batch(batch, cat)
            if data is None:
                continue
            # Response shape: {"snps":[...], "results":[...]}; results dict rows
            snps = data.get("snps") or []
            results = data.get("results") or []
            for s in snps:
                key = (s.get("snp") or s.get("rsid"), s.get("hg38_coordinates") or s.get("hg19_coordinates"))
                if key in seen_snp_keys:
                    continue
                seen_snp_keys.add(key)
                all_snps.append(s)
            for row in results:
                rec = dict(row)
                rec["_catalogue"] = cat
                all_results.append(rec)
            time.sleep(1.5)  # be polite

    # Write results
    if all_results:
        # Union of keys for stable header
        keys = []
        seen_k = set()
        for r in all_results:
            for k in r.keys():
                if k not in seen_k:
                    keys.append(k); seen_k.add(k)
        with open("phenoscanner_results.tsv", "w", newline="") as f:
            w = csv.DictWriter(f, fieldnames=keys, delimiter="\t", extrasaction="ignore")
            w.writeheader()
            for r in all_results:
                w.writerow({k: (r.get(k) if r.get(k) is not None else "") for k in keys})
        sys.stderr.write(f"Wrote phenoscanner_results.tsv ({len(all_results)} rows, {len(keys)} cols)\n")
    else:
        # still emit empty header so downstream harmoniser doesn't crash
        with open("phenoscanner_results.tsv", "w") as f:
            f.write("query_variant\tcatalogue\tnote\n")
            f.write("NA\tNA\tno_rows_returned_or_api_failed\n")
        sys.stderr.write("WARNING: no result rows returned across any catalogue.\n")

    if all_snps:
        keys = []
        seen_k = set()
        for r in all_snps:
            for k in r.keys():
                if k not in seen_k:
                    keys.append(k); seen_k.add(k)
        with open("phenoscanner_snps.tsv", "w", newline="") as f:
            w = csv.DictWriter(f, fieldnames=keys, delimiter="\t", extrasaction="ignore")
            w.writeheader()
            for r in all_snps:
                w.writerow({k: (r.get(k) if r.get(k) is not None else "") for k in keys})
        sys.stderr.write(f"Wrote phenoscanner_snps.tsv ({len(all_snps)} rows)\n")
    else:
        with open("phenoscanner_snps.tsv", "w") as f:
            f.write("snp\tnote\nNA\tno_snp_rows_returned\n")

if __name__ == "__main__":
    main()
