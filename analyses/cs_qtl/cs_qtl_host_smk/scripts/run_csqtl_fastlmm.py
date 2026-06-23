#!/usr/bin/env python
"""
cs-QTL fastLMM wrapper.

Near-verbatim port of `eqtl_smk/scripts/run_fastlmm.py` with two deviations:

  1. `leave_out_one_chrom=False` — cross-organism: chromosomes do not
     correspond between host and parasite, so the per-chromosome leave-out
     has no meaning here (design v6 §4, §7).

  2. `--direction` CLI flag (host_anchored | parasite_anchored) — used
     only for output bookkeeping; the LMM call itself is identical
     between scans.

Phenotype is pulled column-wise from a wide TSV (FID, IID, anchor_1,
anchor_2, ...). Matches the eQTL pattern of one column = one phenotype.
"""

import argparse
import os

import pandas as pd
from fastlmm.association import single_snp


parser = argparse.ArgumentParser()
parser.add_argument("--direction", choices=["host_anchored", "parasite_anchored"],
                    required=True,
                    help="Bookkeeping only — labels the output rows.")
parser.add_argument("--pheno-anchor", required=True,
                    help="Anchor SNP ID = column name in --anchor-matrix")
parser.add_argument("--anchor-matrix", required=True,
                    help="Wide TSV: FID, IID, <anchor_1>, <anchor_2>, ...")
parser.add_argument("--covar", required=True)
parser.add_argument("--plink-prefix", required=True,
                    help="BED prefix for test SNPs (partner organism, genome-wide)")
parser.add_argument("--ld-bed-covar", required=True,
                    help="BED prefix for K0 (test_snps organism, LD-pruned)")
parser.add_argument("--out", required=True)
args = parser.parse_args()


# Pull the anchor column as the phenotype
anchor_df = pd.read_csv(args.anchor_matrix, sep="\t")
if args.pheno_anchor not in anchor_df.columns:
    raise SystemExit(
        f"anchor '{args.pheno_anchor}' not in matrix columns: "
        f"{anchor_df.columns.tolist()[:5]}..."
    )

pheno_df = anchor_df[["FID", "IID", args.pheno_anchor]].dropna()
pheno_df.columns = ["FID", "IID", "pheno"]

# fastLMM expects header-less three-column TSV
os.makedirs(os.path.dirname(args.out) or ".", exist_ok=True)
pheno_path = args.out + ".pheno.tmp"
pheno_df.to_csv(pheno_path, sep="\t", index=False, header=False)


# Run FastLMM
results = single_snp(
    test_snps=args.plink_prefix,
    pheno=pheno_path,
    covar=args.covar,
    K0=args.ld_bed_covar,
    leave_out_one_chrom=False,   # cross-organism: chroms don't correspond
    count_A1=False,              # suppress allele-count warning
)


# Bookkeeping columns
results["pheno_anchor"] = args.pheno_anchor
results["direction"] = args.direction

results.to_csv(args.out, sep="\t", index=False)

# Clean up the temp pheno file
if os.path.exists(pheno_path):
    os.remove(pheno_path)
