#!/usr/bin/env python3
"""
build_idc_density_pheno.py
--------------------------
Provenance for `idc_density_pheno.tsv` — the parasite IDC absolute-density
phenotype table for the host-genotype warpedLMM scan.

Run locally from the Human_GWAS project root. Inputs are all local:

  drafts/idc_models/scaden_mean_proportions_pb.txt   P. berghei Scaden proportions (6-stage: ring/troph/schizont + gametocyte dev/female/male, +asexual/sexual)
  drafts/idc_models/scaden_mean_proportions_pk.txt   P. knowlesi Scaden proportions (3-stage asexual only)
  Figures/Transcriptomics/full_meta_for_de.tsv       RNA library -> studyid + microscopy parasitaemia

Design (agreed 2026-08):
  * PRIMARY outcome scale = ABSOLUTE STAGE DENSITY = stage_proportion x total_parasitaemia,
    fed to warpedLMM as log10(density + 1). This breaks compositional closure using an
    external total (microscopy parasitaemia), so each stage abundance is unconstrained and
    parasitaemia is NOT a covariate downstream.
  * P. berghei is the PRIMARY reference (manuscript's main IDC model; only reference that
    yields gametocytes; 24 h cycle + gametocyte kinetics closest to Pk). It supplies all
    scanned outcomes: gam_total (sexual), gam_female, gam_male, ring, troph, schizont.
  * P. knowlesi is an INDEPENDENT-REFERENCE SENSITIVITY check on the asexual stages only
    (ring_pk, troph_pk, schizont_pk). The two references disagree on absolute asexual
    composition (dominant stage flips in ~91% of samples) so PK is NOT spliced into the PB
    composition — it is used solely for direction-concordance on ring/troph. Schizont is
    reference-unstable (cross-ref Spearman rho ~0.29) and flagged accordingly.
  * COMPOSITION outcome `sexasex_bal` = log(sexual / asexual) from the PB proportions —
    a between-stage balance that is BOTH closure-free (unconstrained) AND burden-free
    (total parasitaemia cancels in the ratio). This is the clean test of host-genetics ↔
    sexual commitment, independent of the total-burden term that dominates the density
    outcomes. Age/sex covariates only; no parasitaemia in outcome or covariate.

ID harmonisation:
  Scaden sample_ids carry sequencing suffixes and a ZS_/SBH variant
  (e.g. PK_SB_RNA_101_DKDL240033600-1A_..., ZS_PK_SBH_RNA_005...). Collapse every id to its
  PK_SB[H]_RNA_### stem, then join to full_meta_for_de.sampleid (same stem) -> studyid.
  studyid is the universal patient key (== host GWAS `Sample`). Duplicate libraries per
  studyid are mean-collapsed on proportions (none present at time of writing; 213 unique).

Output: idc_density_pheno.tsv, keyed on studyid, one row per transcriptomic subject.
Rows with missing parasitaemia get empty outcomes (excluded downstream by the inner join
to hw_maf.fam). The host-genotype intersection (analysis n) is applied on Gadi in the Rmd.
"""
import csv, math, re, os
from collections import defaultdict

PB   = "drafts/idc_models/scaden_mean_proportions_pb.txt"
PK   = "drafts/idc_models/scaden_mean_proportions_pk.txt"
META = "Figures/Transcriptomics/full_meta_for_de.tsv"
OUT  = "idc_density_pheno.tsv"

STEM = re.compile(r'PK_SBH?_RNA_\d+')
def stem(x):
    m = STEM.search(x)
    return m.group(0) if m else None

def load(fn):
    return {r["sample_id"]: r for r in csv.DictReader(open(fn), delimiter="\t")}

pk, pb = load(PK), load(PB)
meta = list(csv.DictReader(open(META), delimiter="\t"))
meta_by_stem = {stem(r["sampleid"]): r for r in meta if stem(r["sampleid"])}

# one record per RNA library, carrying both references' stage proportions
recs = []
for lib in pk:
    if lib not in pb:
        continue
    mr = meta_by_stem.get(stem(lib))
    if mr is None or mr["studyid"] in ("", "NA", None):
        continue
    p = mr["parasitemia"]
    rec = dict(studyid=mr["studyid"],
               para=(float(p) if p not in ("", "NA") else None))
    for c in ["ring", "trophozoite", "schizont"]:
        rec[c + "_pk"] = float(pk[lib][c])
    for c in ["ring", "trophozoite", "schizont",
              "gametocyte_female", "gametocyte_male", "sexual"]:
        rec[c] = float(pb[lib][c])
    recs.append(rec)

# mean-collapse duplicate libraries to one row per studyid
by = defaultdict(list)
for r in recs:
    by[r["studyid"]].append(r)
propcols = ["ring_pk", "trophozoite_pk", "schizont_pk",
            "ring", "trophozoite", "schizont",
            "gametocyte_female", "gametocyte_male", "sexual"]

def L(x):
    return round(math.log10(x + 1.0), 6)

cols = ["studyid", "para", "n_lib",
        "gam_total_dens_log", "gam_female_dens_log", "gam_male_dens_log",
        "ring_dens_log", "troph_dens_log", "schizont_dens_log",
        "ring_pk_dens_log", "troph_pk_dens_log", "schizont_pk_dens_log",
        "sexasex_bal"]

rows = []
for sid, rs in by.items():
    paras = [x["para"] for x in rs if x["para"] is not None]
    para = sum(paras) / len(paras) if paras else None
    m = {c: sum(x[c] for x in rs) / len(rs) for c in propcols}
    o = dict(studyid=sid, para=("" if para is None else round(para, 2)), n_lib=len(rs))
    # sexual:asexual balance = log(sexual/asexual). Burden-free (parasitaemia cancels in the
    # ratio), so it is defined from proportions alone — even when parasitaemia is missing.
    sx = m["sexual"]
    o["sexasex_bal"] = round(math.log(sx / (1.0 - sx)), 6) if 0.0 < sx < 1.0 else ""
    if para is None:
        for n in cols[3:]:
            if n != "sexasex_bal":
                o[n] = ""
    else:
        o["gam_total_dens_log"]  = L(m["sexual"]            * para)  # HEADLINE: sexual/gametocyte density
        o["gam_female_dens_log"] = L(m["gametocyte_female"] * para)
        o["gam_male_dens_log"]   = L(m["gametocyte_male"]   * para)
        o["ring_dens_log"]       = L(m["ring"]              * para)
        o["troph_dens_log"]      = L(m["trophozoite"]       * para)
        o["schizont_dens_log"]   = L(m["schizont"]          * para)
        o["ring_pk_dens_log"]    = L(m["ring_pk"]           * para)  # PK sensitivity (asexual only)
        o["troph_pk_dens_log"]   = L(m["trophozoite_pk"]    * para)
        o["schizont_pk_dens_log"]= L(m["schizont_pk"]       * para)  # reference-unstable — report cautiously
    rows.append(o)

with open(OUT, "w", newline="") as f:
    w = csv.DictWriter(f, fieldnames=cols, delimiter="\t")
    w.writeheader()
    for o in rows:
        w.writerow(o)

usable = sum(1 for o in rows if o["gam_total_dens_log"] != "")
print(f"wrote {OUT}: {len(rows)} studyids, {usable} with parasitaemia (usable). "
      f"Host-genotype intersection is applied on Gadi (expected analysis n ~158).")
