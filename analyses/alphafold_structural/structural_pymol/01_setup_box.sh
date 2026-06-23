#!/usr/bin/env bash
# Install the structural-analysis tools INTO the vvg-box via micromamba.
# Run once. Safe to re-run.
set -euo pipefail

BOX=/Users/jacobwestaway/Desktop/Menzies/Publications/Human_GWAS/vvg-box

# 1. activate the box (sets MAMBA_ROOT_PREFIX + activates env 'vvg-box')
source "${BOX}/bin/activate"

# 2. install tools into the box's env
#    - pymol-open-source : scriptable molecular graphics (figure)
#    - biopython         : quantitative contact/distance analysis
#    - foldseek          : local structural search (optional; web server also fine)
micromamba install -y -n vvg-box -c conda-forge -c bioconda \
    pymol-open-source biopython foldseek

# 3. sanity check
echo "---- versions ----"
python -c "import Bio; print('biopython', Bio.__version__)"
pymol -cq -d "print('pymol ok')" 2>/dev/null || echo "pymol: check (see notes)"
foldseek version 2>/dev/null || echo "foldseek: check (see notes)"

# NOTES / fallbacks (let Claude Code handle if hit):
#  * pymol-open-source: if no osx-arm64 build resolves, try adding  -c schrodinger  (pymol),
#    or install via pip in the env:  pip install pymol-open-source-whl  (community wheel).
#  * foldseek: bioconda osx-arm64 may be missing -> use the official macOS binary from
#    https://github.com/steineggerlab/foldseek/releases  OR just use the web server
#    (https://search.foldseek.com) for the parasite models. Local foldseek is optional.
