#!/usr/bin/env python3
"""
NLRP3 T954M interface analysis (no GUI) -- the defensible numbers for the text.

Finds UniProt Thr954 by its LRR sequence motif (robust to each PDB's author
numbering) and measures whether it sits at a protein-protein interface:

  6NPY : NLRP3 + NEK7        -> contacts from Thr954 to the NEK7 chain
  7PZC : inactive NLRP3 cage -> contacts from Thr954 to neighbouring subunits

Run (inside the box):  python 02_nlrp3_interface.py
Needs biopython. Downloads CIFs from RCSB (local internet, not the sandbox).
"""
import os, urllib.request
from Bio.PDB import MMCIFParser, NeighborSearch

AA3to1 = {'ALA':'A','ARG':'R','ASN':'N','ASP':'D','CYS':'C','GLN':'Q','GLU':'E',
          'GLY':'G','HIS':'H','ILE':'I','LEU':'L','LYS':'K','MET':'M','PHE':'F',
          'PRO':'P','SER':'S','THR':'T','TRP':'W','TYR':'Y','VAL':'V'}

MOTIF = "DNCNLTSHCC"   # LRR repeat spanning Thr954; the T is at motif index 5
T_IDX = 5
CUTOFF = 4.5           # heavy-atom contact distance (Angstrom)

def fetch_cif(pdb):
    f = f"{pdb.lower()}.cif"
    if not os.path.exists(f):
        urllib.request.urlretrieve(f"https://files.rcsb.org/download/{pdb.upper()}.cif", f)
    return f

def res_seq(chain):
    return [(r, AA3to1[r.get_resname()]) for r in chain
            if r.id[0] == ' ' and r.get_resname() in AA3to1]

def find_thr954(model):
    for ch in model:
        rs = res_seq(ch)
        s = "".join(c for _, c in rs)
        i = s.find(MOTIF)
        if i != -1 and rs[i + T_IDX][0].get_resname() == "THR":
            return ch.id, rs[i + T_IDX][0]
    return None, None

def heavy(entity):
    return [a for a in entity.get_atoms() if a.element != "H"]

def analyse(pdb):
    print(f"\n===== {pdb} =====")
    model = MMCIFParser(QUIET=True).get_structure(pdb, fetch_cif(pdb))[0]
    tchain, thr = find_thr954(model)
    if thr is None:
        print("  Thr954 motif not found - inspect manually."); return
    print(f"  Thr954 = chain {tchain}, author residue {thr.id[1]} ({thr.get_resname()})")
    ns = NeighborSearch(heavy(model))
    contacts = {}
    for a in heavy(thr):
        for b in ns.search(a.coord, CUTOFF):
            pr = b.get_parent(); pch = pr.get_parent().id
            if pch == tchain:               # intra-subunit -> skip
                continue
            key = (pch, pr.id[1], pr.get_resname())
            contacts[key] = min(contacts.get(key, 9e9), a - b)
    if contacts:
        print(f"  >> INTERFACE: Thr954 contacts {len(contacts)} residue(s) on other chain(s) (<{CUTOFF} A):")
        for (pch, ri, rn), d in sorted(contacts.items(), key=lambda x: x[1]):
            print(f"       chain {pch} {rn}{ri}   min {d:.2f} A")
    else:
        nearest = min((a - b) for a in heavy(thr) for b in heavy(model)
                      if b.get_parent().get_parent().id != tchain)
        print(f"  >> NO inter-chain contact <{CUTOFF} A -> Thr954 NOT at this interface "
              f"(nearest other-chain atom {nearest:.1f} A)")

if __name__ == "__main__":
    for pdb in ["6NPY", "7PZC"]:
        analyse(pdb)
    print("\nInterpretation: contacts in 6NPY = NEK7 interface; in 7PZC = cage/oligomerisation interface.")
    print("Given AlphaMissense ~benign, 'NOT at interface' would be the consistent, expected result.")
