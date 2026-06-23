"""
Build a gene-level summary from parasitemia warpedLMM full_annotation files.

For each unique gene that appears in any parasitemia hit (across MAF 5/3/1 covar
and HBA models, sig OR sug threshold):
  - Best (lowest) p-value
  - Best lead SNP (rsID or chr:pos label)
  - Position
  - Best effect size (Beta) and SE
  - Whether it appears in the primary MAF 5% covar at sig
  - Which MAF tiers it appears in
  - Whether it's also a severity gene (shared) or parasitemia-specific

Cross-references against `GWAS_gene_annotations.xlsx` (severity) to flag
"parasitemia-specific" rows.

Outputs `scripts/parasitemia_gene_list.tsv` for the next step (lit search).
"""

from __future__ import annotations

from pathlib import Path
import pandas as pd
import openpyxl

ROOT = Path(__file__).resolve().parent.parent
FIG = ROOT / "Figures"
SCRIPTS = ROOT / "scripts"

SIG_THRESHOLD = 5e-8

PARA_COVAR = {
    "MAF5_covar": FIG / "1000g_para" / "full_annotation.tsv",
    "MAF3_covar": FIG / "1000g_para" / "full_annotation_maf3.tsv",
    "MAF1_covar": FIG / "1000g_para" / "full_annotation_maf1.tsv",
}
PARA_HBA = {
    "MAF5_hba": FIG / "1000g_para" / "hba" / "full_annotation.tsv",
    "MAF3_hba": FIG / "1000g_para" / "hba" / "full_annotation_maf3.tsv",
    "MAF1_hba": FIG / "1000g_para" / "hba" / "full_annotation_maf1.tsv",
}

# Load severity gene list from existing xlsx
SEV_XLSX = ROOT / "GWAS_gene_annotations.xlsx"


def load_parasitemia_table(path: Path, model_label: str) -> pd.DataFrame:
    df = pd.read_csv(path, sep="\t")
    df = df.rename(columns={"Beta": "Effect", "gene_name": "Gene"})
    df = (df.sort_values(["Chr", "Pos", "PValue"])
            .drop_duplicates(subset=["Chr", "Pos"], keep="first"))
    df["Model"] = model_label
    df["Chr"] = df["Chr"].astype(str)
    df["Pos"] = df["Pos"].astype(int)
    return df


def load_severity_genes() -> set[str]:
    """Extract gene symbols from the severity GWAS_gene_annotations.xlsx
    Gene Summary sheet."""
    wb = openpyxl.load_workbook(SEV_XLSX)
    ws = wb["Gene Summary"]
    rows = list(ws.iter_rows(values_only=True))
    header = rows[0]
    gene_col = header.index("Gene Symbol")
    severity_genes = set()
    for row in rows[1:]:
        if row[gene_col]:
            # GIMAP1-GIMAP5 style cluster names → take both
            for part in str(row[gene_col]).split("-"):
                severity_genes.add(part.strip())
            severity_genes.add(str(row[gene_col]).strip())
    return severity_genes


def main() -> None:
    # Load all parasitemia tables
    all_rows = []
    for model, path in {**PARA_COVAR, **PARA_HBA}.items():
        if not path.exists():
            print(f"  ! missing: {path}")
            continue
        df = load_parasitemia_table(path, model)
        all_rows.append(df)
    big = pd.concat(all_rows, ignore_index=True)
    print(f"Loaded {len(big)} rows across {len(all_rows)} model tables")

    # Filter out rows with no gene annotation
    annotated = big[big["Gene"].notna() & (big["Gene"] != "NA")].copy()
    print(f"Annotated rows (gene_name present): {len(annotated)}")

    # Per-gene aggregation
    agg = (
        annotated.groupby("Gene")
        .agg(
            best_PValue=("PValue", "min"),
            n_snps=("Pos", "nunique"),
            chr=("Chr", "first"),
        )
        .reset_index()
    )

    # For each gene, pull best-SNP details
    best_snp_rows = []
    for gene in agg["Gene"]:
        gene_rows = annotated[annotated["Gene"] == gene]
        best = gene_rows.sort_values("PValue").iloc[0]
        models = sorted(gene_rows["Model"].unique())
        in_primary = "MAF5_covar" in models and (gene_rows[gene_rows["Model"] == "MAF5_covar"]["PValue"].min() <= SIG_THRESHOLD)
        # Take the rsID/label that wins on p-value
        rsid = best.get("rsID", None)
        label = best.get("label", None)
        is_imputed = best.get("is_imputed", None)
        best_snp_rows.append({
            "Gene": gene,
            "best_rsID": rsid,
            "best_label": label,
            "Chr": best["Chr"],
            "Pos": int(best["Pos"]),
            "best_PValue": best["PValue"],
            "best_Effect": best["Effect"],
            "best_SE": best["SE"],
            "is_imputed": is_imputed,
            "models": ", ".join(models),
            "n_snps_total": len(gene_rows),
            "n_unique_pos": gene_rows["Pos"].nunique(),
            "in_primary_MAF5_covar_sig": bool(in_primary),
            "min_p_MAF5_covar": gene_rows[gene_rows["Model"] == "MAF5_covar"]["PValue"].min()
                if "MAF5_covar" in models else None,
            "min_p_MAF3_covar": gene_rows[gene_rows["Model"] == "MAF3_covar"]["PValue"].min()
                if "MAF3_covar" in models else None,
            "min_p_MAF1_covar": gene_rows[gene_rows["Model"] == "MAF1_covar"]["PValue"].min()
                if "MAF1_covar" in models else None,
            "min_p_MAF5_hba": gene_rows[gene_rows["Model"] == "MAF5_hba"]["PValue"].min()
                if "MAF5_hba" in models else None,
        })

    genes_df = pd.DataFrame(best_snp_rows).sort_values("best_PValue").reset_index(drop=True)

    # Cross-reference with severity
    severity_genes = load_severity_genes()
    print(f"Severity gene symbols loaded: {len(severity_genes)}")

    def overlap_flag(gene: str) -> str:
        if gene in severity_genes:
            return "shared_with_severity"
        return "parasitemia_specific"

    genes_df["overlap_with_severity"] = genes_df["Gene"].apply(overlap_flag)

    # Sort: primary hits first, then by p-value
    genes_df = genes_df.sort_values(
        ["in_primary_MAF5_covar_sig", "best_PValue"],
        ascending=[False, True]
    ).reset_index(drop=True)

    out_path = SCRIPTS / "parasitemia_gene_list.tsv"
    genes_df.to_csv(out_path, sep="\t", index=False)
    print(f"\nWrote {len(genes_df)} genes to {out_path}")

    # Quick stats
    n_primary = int(genes_df["in_primary_MAF5_covar_sig"].sum())
    n_specific = int((genes_df["overlap_with_severity"] == "parasitemia_specific").sum())
    n_shared = int((genes_df["overlap_with_severity"] == "shared_with_severity").sum())
    print(f"\n  Primary MAF 5% covar sig genes:  {n_primary}")
    print(f"  Total unique genes annotated:    {len(genes_df)}")
    print(f"  Shared with severity GWAS:       {n_shared}")
    print(f"  Parasitemia-specific:            {n_specific}")
    print(f"  Parasitemia-specific @ primary:  {int(((genes_df['in_primary_MAF5_covar_sig']) & (genes_df['overlap_with_severity'] == 'parasitemia_specific')).sum())}")


if __name__ == "__main__":
    main()
