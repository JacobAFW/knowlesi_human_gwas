"""
Identify parasitemia loci that drop out (sig → below sig, or sig → sug, or
sug → below sug) when hba37 is added to the covariate set (covar → HBA model).

Compares per-locus p-values between PARA_COVAR (age+sex) and PARA_HBA
(age+sex+hba37) at the same MAF tier. Restricted to MAF 5% as the primary
comparison (cleanest N, deepest coverage).

The question this answers: are the dropouts likely confounded by alpha-thal
(the 8/24 figure flagged in the decision summary)? Or are they reduced-N
artefacts of the HBA-typed subset being a fraction of the full cohort?

Outputs scripts/hba_dropout_list.tsv.
"""

from __future__ import annotations
from pathlib import Path
import pandas as pd

ROOT = Path(__file__).resolve().parent.parent
FIG = ROOT / "Figures"
SCRIPTS = ROOT / "scripts"

SIG = 5e-8
SUG = 1e-5
LOCUS_KB = 500_000

PARA_COVAR_MAF5 = FIG / "1000g_para" / "full_annotation.tsv"
PARA_HBA_MAF5 = FIG / "1000g_para" / "hba" / "full_annotation.tsv"


def load(path: Path) -> pd.DataFrame:
    df = pd.read_csv(path, sep="\t")
    df = df.rename(columns={"Beta": "Effect", "gene_name": "Gene"})
    df = (df.sort_values(["Chr", "Pos", "PValue"])
            .drop_duplicates(subset=["Chr", "Pos"], keep="first"))
    df["Chr"] = df["Chr"].astype(str)
    df["Pos"] = df["Pos"].astype(int)
    return df


def clump(df: pd.DataFrame, threshold: float) -> pd.DataFrame:
    sub = df[df["PValue"] <= threshold].copy().sort_values(["Chr", "Pos"]).reset_index(drop=True)
    if sub.empty:
        return sub.assign(locus_id=pd.Series(dtype=int))
    locus_id, cur_id, prev_chr, prev_pos = [], 0, None, -10 * LOCUS_KB
    for _, r in sub.iterrows():
        if r["Chr"] != prev_chr or r["Pos"] - prev_pos > LOCUS_KB:
            cur_id += 1
        locus_id.append(cur_id)
        prev_chr, prev_pos = r["Chr"], r["Pos"]
    sub["locus_id"] = locus_id
    leads = sub.sort_values("PValue").groupby("locus_id", as_index=False).first()
    return leads.sort_values(["Chr", "Pos"]).reset_index(drop=True)


def lookup_in_table(table: pd.DataFrame, chr_: str, pos: int, within_bp: int = LOCUS_KB) -> dict:
    """Find the best (lowest-p) SNP in `table` within ±within_bp of (chr, pos)."""
    same = table[(table["Chr"] == str(chr_)) & ((table["Pos"] - pos).abs() <= within_bp)]
    if same.empty:
        return {"found": False, "PValue": None, "Pos": None, "rsID": None, "Gene": None, "Effect": None}
    best = same.sort_values("PValue").iloc[0]
    return {
        "found": True,
        "PValue": float(best["PValue"]),
        "Pos": int(best["Pos"]),
        "rsID": best.get("rsID"),
        "Gene": best.get("Gene"),
        "Effect": float(best["Effect"]) if pd.notna(best["Effect"]) else None,
    }


def main() -> None:
    covar = load(PARA_COVAR_MAF5)
    hba = load(PARA_HBA_MAF5)

    covar_sig_leads = clump(covar, SIG)
    covar_sug_leads = clump(covar, SUG)

    print(f"covar sig leads: {len(covar_sig_leads)}, sug leads: {len(covar_sug_leads)}")
    print(f"HBA total rows: {len(hba)}")

    # For each covar lead, check status in HBA
    rows = []
    for src_label, leads in [("covar_sig", covar_sig_leads), ("covar_sug", covar_sug_leads)]:
        for _, lead in leads.iterrows():
            hba_match = lookup_in_table(hba, lead["Chr"], lead["Pos"])
            covar_p = float(lead["PValue"])

            if not hba_match["found"]:
                status = "absent_from_HBA"
            elif hba_match["PValue"] <= SIG:
                status = "remains_sig"
            elif hba_match["PValue"] <= SUG:
                status = "drop_to_sug"
            else:
                status = "drop_below_threshold"

            rows.append({
                "source_tier": src_label,
                "Chr": lead["Chr"],
                "Pos": int(lead["Pos"]),
                "rsID_or_label": lead.get("rsID") or lead.get("label"),
                "Gene": lead.get("Gene"),
                "covar_PValue": covar_p,
                "covar_Effect": float(lead["Effect"]) if pd.notna(lead["Effect"]) else None,
                "hba_PValue": hba_match["PValue"],
                "hba_Effect": hba_match["Effect"],
                "hba_Gene": hba_match["Gene"],
                "p_log10_shift": (
                    None if hba_match["PValue"] is None
                    else round(-((-1) * (pd.np.log10(hba_match["PValue"])
                                          - pd.np.log10(covar_p))) if hasattr(pd, "np")
                          else (((1) * (__import__("math").log10(covar_p)
                                         - __import__("math").log10(hba_match["PValue"])))), 2)
                ),
                "status": status,
            })

    df = pd.DataFrame(rows)
    df = df.sort_values(["source_tier", "covar_PValue"]).reset_index(drop=True)

    out = SCRIPTS / "hba_dropout_list.tsv"
    df.to_csv(out, sep="\t", index=False)
    print(f"\nWrote {len(df)} rows to {out}")

    # Summary
    print("\n=== Status counts ===")
    for tier in ["covar_sig", "covar_sug"]:
        sub = df[df["source_tier"] == tier]
        print(f"\n{tier}: {len(sub)} loci")
        print(sub["status"].value_counts().to_string())


if __name__ == "__main__":
    main()
