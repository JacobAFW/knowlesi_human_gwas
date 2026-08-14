#!/usr/bin/env python3
"""Provenance: how inputs/hbe_clinical_indices.tsv was produced.

Red-cell indices (mcv, hb, hct, rbc) were extracted from the clinical master
spreadsheet `Figures/1000g/Alpha_globin_metadata_for_Hans_23.3.23.xlsx`
(sheet "Data", key column `code` = study_code). MCH is not recorded in the
master; mch_derived = Hb*10/RBC (pg) is provided for reference only and is NOT
used in the analysis ladder. Re-run to regenerate the tsv from the xlsx.
"""
import pandas as pd, numpy as np
XLSX = "Alpha_globin_metadata_for_Hans_23.3.23.xlsx"   # set path to the clinical master
d = pd.read_excel(XLSX, sheet_name="Data")[["code","mcv","hb","hct","rbc"]].copy()
d["code"] = d["code"].astype(str)
d["mch_derived"] = np.where(d.rbc > 0, d.hb*10.0/d.rbc, np.nan)
d.dropna(subset=["code"]).to_csv("inputs/hbe_clinical_indices.tsv", sep="\t", index=False)
