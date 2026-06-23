# Structural analysis — run via the vvg-box (PyMOL + biopython + foldseek)

All tools live inside the vvg-box (vivaxGEN box); nothing installed system-wide.
Intended to be run by Claude Code on the Mac, which can troubleshoot install/API hiccups live.

## Order of operations

1. **Install tools into the box** (once):
   ```
   bash 01_setup_box.sh
   ```

2. **Activate the box** for any later run:
   ```
   source /Users/jacobwestaway/Desktop/Menzies/Publications/Human_GWAS/vvg-box/bin/activate
   ```

3. **NLRP3 quantitative interface analysis** (the numbers for the text):
   ```
   python 02_nlrp3_interface.py
   ```
   Prints, for 6NPY (NEK7) and 7PZC (cage), whether Thr954 makes inter-chain
   contacts (<4.5 A) and to which residues. Finds Thr954 by LRR motif, so it's
   robust to each structure's author numbering.

4. **NLRP3 figure** (supplementary panel):
   ```
   pymol -cq 03_nlrp3_figure.py
   ```
   Saves nlrp3_T954M_6npy.png — Thr954 (modelled to Met) coloured at the NEK7
   chain, with any NEK7 residues within 4.5 A shown.

5. **Foldseek for parasite genes** — only for AlphaFold models that PASS the
   pLDDT check (mean >~70 / a clear confident domain). Web server is the easy
   default; for local runs:
   ```
   ./run_foldseek.sh path/to/top_ranked_model.pdb
   ```
   NOTE: PKA1H_140026800 (NLRP3's partner) FAILED prediction (mean pLDDT 32,
   pTM 0.20) — do NOT Foldseek it. Use only confident models.

## Expected result / framing
AlphaMissense for T954M is ~0.33 (likely benign). So the most likely, and fully
consistent, outcome of step 3 is "Thr954 NOT at the NEK7/cage interface" -> a
clean supplementary result, no overclaiming. If it IS at an interface, note the
minor tension in the text.
