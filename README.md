# Genomic drivers of severe *Plasmodium knowlesi* malaria

This repository contains all analysis code and workflows accompanying:

**Genomic drivers of severe *Plasmodium knowlesi* malaria** (Westaway et al., 2026)

We combine a host genome-wide association study (GWAS) of severity and
parasitaemia phenotypes with cross-species *trans* association (cs-QTL),
phenome-wide lookups (PheWAS), and structural modelling to identify host and
parasite genetic factors that shape the clinical course of *P. knowlesi*
infection. The pipeline spans Axiom array genotyping and imputation on HPC
(NCI Gadi), genome-wide and X-chromosome association testing, cs-QTL mapping,
candidate prioritisation, and AlphaFold/foldseek structural analysis of lead
variants.

> **This repository contains code only.** No individual-level genotype,
> phenotype, expression or sequence data are included. See **Data
> availability** below.

---

### 🧬 Analyses included

- [x] **Axiom array genotyping** (Affymetrix APT: DQC, genotype calling, QC) — HPC / Gadi
- [x] **Imputation** against the 1000 Genomes reference panel
- [x] **Host GWAS** of severity and parasitaemia (FastLMM; warpedLMM for continuous traits), including model selection
- [x] **X-chromosome (X-WAS) analysis** and severity-vs-parasitaemia comparison
- [x] **cs-QTL mapping** (host- and parasite-anchored) via modular Snakemake pipelines, with cross-scan replication
- [x] **Candidate annotation & prioritisation** (Ensembl/biomaRt augmentation, gene-list construction)
- [x] **PheWAS** lookups across Open Targets, GWAS Catalog and PhenoScanner, with LD-proxy generation (PLINK, EAS reference)
- [x] **NLRP3 effector-expression** analysis
- [x] **Structural analysis** of lead variants (AlphaFold/ColabFold models, foldseek homology, PyMOL figures)

### 📂 Directory structure

```plaintext
.
├── README.md
├── LICENSE
├── .gitignore
├── envs/                         # Reproducible software environment
│   ├── environment.lock.yaml     #   exact conda lock file
│   ├── install.sh
│   └── activate.sh
├── pipelines/                    # Upstream, HPC-intensive steps (NCI Gadi)
│   ├── genotyping_axiom_array/   #   Axiom APT genotyping workflow
│   └── imputation/               #   1000G imputation (+ warpedLMM prep)
└── analyses/                     # Downstream analyses
    ├── gwas/                     #   FastLMM/warpedLMM, model selection, plots, annotation
    ├── x_was/                    #   X-chromosome analysis; severity vs parasitaemia
    ├── cs_qtl/                   #   host- & parasite-anchored cs-QTL (Snakemake + scripts)
    ├── phewas/                   #   Open Targets / GWAS Catalog / PhenoScanner + LD proxies
    ├── alphafold_structural/     #   AlphaFold QC, foldseek, PyMOL figures
    └── nlrp3_expression/         #   NLRP3 effector-expression boxplots
```

---

### ⚙️ Software environment

A pinned conda environment is provided in [`envs/`](./envs). To reproduce it:

```bash
bash envs/install.sh      # creates the environment from environment.lock.yaml
source envs/activate.sh
```

HPC steps additionally require, on NCI Gadi: Affymetrix Power Tools (APT),
PLINK, and the relevant reference panels/libraries — paths are configured at
the top of each workflow and in the Snakemake `config/` files. The forked
[warpedLMM-py3](https://github.com/vivaxgen/warpedLMM-py3) is used for GWAS
with continuous phenotypes.

### 🔁 Reproducibility & transparency

All steps — from raw genotyping on HPC through to figure generation — are
captured here as version-controlled scripts and modular Snakemake workflows.
Cluster execution settings live in each pipeline's `config/pbs-submission/`.
File paths in the HPC vignettes point to the original Gadi project space and
should be adapted to your environment.

This is a large codebase; if anything is unclear, please open an issue or
reach out — I'm happy to help.

### 📊 Data availability

Individual-level human genotype and phenotype data are subject to participant
consent and ethics restrictions and are **not** distributed here. Data access,
controlled-access repositories, and accession numbers are described in the
**Data Availability** statement of the manuscript. Public reference structures
referenced by the structural scripts (e.g. PDB entries) are available from
their respective archives.

### 📄 Citation

If you use this code, please cite the manuscript (citation/DOI to be added on
publication) and this repository (archived release DOI via Zenodo — see
release notes).

### 📄 License

Released under the [MIT License](./LICENSE).
