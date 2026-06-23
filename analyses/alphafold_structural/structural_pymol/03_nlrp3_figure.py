"""
PyMOL figure: NLRP3 Thr954 (modelled -> Met) at the NEK7 interface (6NPY).
Headless run:  pymol -cq 03_nlrp3_figure.py
Output: nlrp3_T954M_6npy.png  (300 dpi)

Locates Thr954 by the LRR motif (no hard-coded residue number). To show the WT
Thr instead of the Met, comment out the 'mutagenesis' block.
"""
from pymol import cmd

cmd.fetch("6npy", type="cif", async_=0)
cmd.remove("solvent")
cmd.hide("everything")
cmd.show("cartoon", "polymer")
cmd.color("grey80", "polymer")

# identify chains: NLRP3 (long) vs NEK7 (short) by CA count
chains = cmd.get_chains("polymer")
lens = {c: cmd.count_atoms(f"polymer and chain {c} and name CA") for c in chains}
nlrp3 = max(lens, key=lens.get)
nek7  = min(lens, key=lens.get)
cmd.color("palecyan", f"chain {nek7}")
print(f"NLRP3 chain = {nlrp3}  |  NEK7 chain = {nek7}")

# locate Thr954 by motif within the NLRP3 chain
# build sequence from MODELLED residues only (CA atoms), so seq and resis align
# (get_fastastr returns SEQRES, which includes unresolved gaps)
AA3to1 = {'ALA':'A','ARG':'R','ASN':'N','ASP':'D','CYS':'C','GLN':'Q','GLU':'E',
          'GLY':'G','HIS':'H','ILE':'I','LEU':'L','LYS':'K','MET':'M','PHE':'F',
          'PRO':'P','SER':'S','THR':'T','TRP':'W','TYR':'Y','VAL':'V'}
ca = cmd.get_model(f"chain {nlrp3} and polymer and name CA")
resis = [int(a.resi) for a in ca.atom]
seq = "".join(AA3to1.get(a.resn, "X") for a in ca.atom)
i = seq.find("DNCNLTSHCC")
thr_resi = resis[i + 5] if i != -1 else None
print("Thr954 author resi =", thr_resi)
sel = f"chain {nlrp3} and resi {thr_resi}"

# ---- model the Met mutation (comment out this block to show WT Thr) ----
cmd.wizard("mutagenesis")
cmd.get_wizard().set_mode("MET")
cmd.get_wizard().do_select(sel)
cmd.get_wizard().apply()
cmd.set_wizard()
# -----------------------------------------------------------------------

cmd.show("sticks", sel)
cmd.color("orange", sel)
cmd.util.cnc(sel)

# show any NEK7 residues within 4.5 A (interface, if present)
cmd.select("near", f"(chain {nek7}) within 4.5 of ({sel})")
cmd.show("sticks", "near")
cmd.color("yellow", "near")

cmd.orient(sel)
cmd.zoom(sel, 10)
cmd.set("ray_opaque_background", 0)
cmd.ray(1600, 1200)
cmd.png("nlrp3_T954M_6npy.png", dpi=300)
print("saved nlrp3_T954M_6npy.png")
