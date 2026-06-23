"""
Supplementary structural figures for the two confidently-folded cs-QTL parasite loci.
Headless:  pymol -cq 04_parasite_model_figures.py
(run from alphafold_analyses/ ; needs internet for the optional Foldseek-hit overlay)

For each gene it writes:
  <gene>_model_plddt.png         model coloured by per-residue pLDDT (AlphaFold palette)
  <gene>_model_vs_hit.png        model (pLDDT) superposed on its top Foldseek hit (grey)

WD40 (PKA1H_140043700) -> top PDB hit 5i2t ; CLU (PKA1H_140019400) -> AFDB O15818 (CLU/CLUH).
"""
import glob, os, urllib.request, tempfile
from pymol import cmd

OUT = "structural_pymol"
GENES = [
    dict(gene="PKA1H_140043700", label="WD40",  hit=("pdb",  "5i2t",   "A")),
    dict(gene="PKA1H_140019400", label="CLU",   hit=("afdb", "O15818", None)),
]

def find_model(gene):
    hits = glob.glob(f"outputs/{gene}_af/*/*rank_001*.pdb")
    if not hits:
        raise FileNotFoundError(f"no rank_001 model for {gene}")
    return hits[0]

def colour_plddt(obj):
    # AlphaFold confidence palette on the B-factor column (= pLDDT)
    # PyMOL selectors only allow < / > (no >=), so paint low->high and overwrite.
    cmd.color("orange", f"{obj} and b<50")
    cmd.color("yellow", f"{obj} and b>50")
    cmd.color("cyan",   f"{obj} and b>70")
    cmd.color("blue",   f"{obj} and b>90")

def fetch_hit(kind, ident, chain):
    if kind == "pdb":
        cmd.fetch(ident, "hit", type="pdb", async_=0)
        if chain:
            cmd.remove(f"hit and not chain {chain}")
    else:  # AFDB UniProt model
        for ver in ("v4", "v6"):
            url = f"https://alphafold.ebi.ac.uk/files/AF-{ident}-F1-model_{ver}.pdb"
            try:
                tmp = tempfile.NamedTemporaryFile(suffix=".pdb", delete=False).name
                urllib.request.urlretrieve(url, tmp); cmd.load(tmp, "hit"); break
            except Exception:
                continue

def render(sel, png, w=1600, h=1200):
    cmd.bg_color("white"); cmd.hide("everything")
    cmd.show("cartoon", "polymer"); cmd.orient(sel); cmd.zoom(sel, 3)
    cmd.set("ray_opaque_background", 0); cmd.ray(w, h); cmd.png(png, dpi=300)

for cfg in GENES:
    g, lab = cfg["gene"], cfg["label"]
    cmd.reinitialize()
    cmd.load(find_model(g), "afmodel")
    cmd.remove("afmodel and b<70")     # keep only confident residues (pLDDT >= 70)
    n_ca = cmd.count_atoms("afmodel and name CA")
    print(f"{g} ({lab}): {n_ca} CA atoms remain after pLDDT>=70 trim")
    colour_plddt("afmodel")
    render("afmodel", os.path.join(OUT, f"{g}_model_plddt.png"))
    print(f"{g} ({lab}): pLDDT render done")

    # optional overlay on the top Foldseek hit
    try:
        fetch_hit(*cfg["hit"])
        r = cmd.super("hit", "afmodel")   # structure-based, seq-independent
        cmd.remove("hit and not byres (hit within 8 of afmodel)")
        cmd.color("grey70", "hit"); cmd.set("cartoon_transparency", 0.4, "hit")
        colour_plddt("afmodel")
        render("afmodel or hit", os.path.join(OUT, f"{g}_model_vs_hit.png"))
        print(f"  superposed on {cfg['hit'][1]}: RMSD {r[0]:.2f} A over {r[1]} atoms")
    except Exception as e:
        print(f"  overlay skipped for {g}: {e}")
