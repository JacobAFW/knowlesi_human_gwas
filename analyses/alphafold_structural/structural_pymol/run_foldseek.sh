#!/usr/bin/env bash
# Local Foldseek search for a CONFIDENT AlphaFold model (mean pLDDT >~70).
# Only worth doing for models that pass the pLDDT check (e.g. the WD-repeat /
# Clu-domain / ARM genes). The web server (https://search.foldseek.com) is the
# simpler default and avoids the large local DB downloads below.
#
# Usage:  ./run_foldseek.sh path/to/top_ranked_model.pdb
set -euo pipefail
MODEL="${1:?give a PDB path}"
OUT="$(basename "${MODEL%.*}")_foldseek"; mkdir -p "$OUT"

# Download target DBs on first use (LARGE: PDB ~a few GB, AFDB50 much larger).
foldseek databases PDB        "$OUT/db_pdb"    tmp
# foldseek databases Alphafold/UniProt50  "$OUT/db_afdb50" tmp   # uncomment for AFDB50

foldseek easy-search "$MODEL" "$OUT/db_pdb" "$OUT/hits_pdb.m8" tmp \
    --format-output "query,target,evalue,bits,alntmscore,prob,theader"

echo "=== top structural hits (by TM-score) ==="
sort -k5,5gr "$OUT/hits_pdb.m8" | head -25
echo "full table: $OUT/hits_pdb.m8"
