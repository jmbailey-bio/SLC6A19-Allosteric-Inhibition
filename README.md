# Structural Deconvolution of Human SLC6A19 (B⁰AT1) Allosteric Inhibition Across 14 Cryo-EM States

Not yet passed internal AI review.

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.24926298.svg)](https://doi.org/10.5281/zenodo.24926298)
[![Verified Reproducible](https://github.com/jmbailey-bio/SLC6A19-Allosteric-Inhibition/actions/workflows/verify.yml/badge.svg)](https://github.com/jmbailey-bio/SLC6A19-Allosteric-Inhibition/actions/workflows/verify.yml)
[![License: MIT](https://img.shields.io/badge/License-MIT-blue.svg)](LICENSE)

**Author:** Jacob M. Bailey · Independent Researcher · ORCID [`0009-0000-6433-5772`](https://orcid.org/0009-0000-6433-5772)

## Overview

This open-science repository provides a 100% live-verified, reproducible multi-modal computational analysis of **14 freshly released 2025–2026 cryo-EM structures of human SLC6A19 (B⁰AT1)** across four independent structural biology teams (Pfizer R&D `36XE`–`36XI`; University of Tokyo / Kyoto University / Mitsubishi Tanabe `9KXT`–`9KXV`, `9LSZ`; Aarhus/DANDRITE `34OA`–`34OH`; SUSTech/Yan `9VA2`), integrated with live ClinVar Hartnup disorder 3D variant mapping, Open Targets Platform v4 genetic constraint, indication-stratified OpenFDA FAERS pharmacovigilance, ClinicalTrials.gov v2 PKU pipeline auditing (`N = 72` verified trials), and RDKit 3D conformer validation of eight unsynthesized, unassayed, peripherally restricted allosteric analog hypotheses.

## Key Quantitative Findings

- **Orthogonal Allosteric Subpocket Divergence:** All seven 2025–2026 allosteric inhibitors occupy an extracellular vestibule **12.71–13.75 Å** (centroid; **8.20–9.61 Å** min heavy-atom) from orthosteric L-phenylalanine (`9VA2`) with zero shared pocket residues (`<= 4.5 Å`). Pfizer Compound 20 (`36XI`, `A1DLZ`) merges the cinromide/Cpd 6 and CB3 (`Val50`/`Pro230`/`Tyr231`/`Thr313`) subpockets to bury **565.61 Å² (99.87% buried; 0.75 Å² exposed)**, whereas Tokyo/Kyoto/Mitsubishi Tanabe Compound 3 (`9KXV`, `A1L6W`) diverges **6.39 Å** toward the polar gate (`Arg57`/`Tyr60`/`Tyr128`/`Asp486`), retaining **31.34 Å² solvent exposure (94.53% buried)**.
- **State-Selective Inward-Open Collapse:** In Fab-stabilized inward-open `9LSZ` (scaffold RMSD **0.63 Å** vs. `36XI`; carrying 7 resolved core mutations plus an eighth unmodeled C-terminal construct mutation `C610A` in `_struct_ref_seq_dif`), gating helices undergo large transitions (`TM1a` **6.05 Å**, `TM1b` **5.24 Å**, `TM6a` **3.69 Å**, `TM6b` **4.21 Å**, `TM10` **2.70 Å**) that collapse the allosteric vestibule (**11–22 severe atomic clashes `< 2.50 Å`** for native inhibitors).
- **Hartnup Variant & Partner Interface Forensics:** Across 16 live ClinVar `SLC6A19` missense variants (9 strict P/LP + 7 conflicting-with-P/LP), **`Arg57`** (`p.Arg57His`, `VCV002430279.2`) is the sole residue within `<= 6.0 Å` of both allosteric sites (**3.45 Å** backbone `CA`–`O1` contact to `9KXV`, **5.78 Å** to `36XI`). Renal collectrin (`34OA`, **1,324.11 Å²** BSA) buries **10.1%** more interface area than intestinal ACE2 (`34OC`, **1,202.51 Å²**) while sharing **28/32** SLC6A19 contact residues (**Jaccard = 0.875**; `>= 10.30 Å` from `36XI`, accessory partner chains `>= 17.36 Å` from the allosteric pocket).
- **PKU Pharmacovigilance, Pipeline & Genetics:** In mutually exclusive PKU-indication-stratified OpenFDA FAERS (`N = 10,969` PKU ICSRs; `5,657` pegvaliase-only vs. `4,685` sapropterin-only), pegvaliase shows strong spontaneous ICSR disproportionality (not clinical incidence; subject to REMS notoriety and indication-severity channeling) for anaphylaxis (**ROR = 79.44**, 95% CI 25.45–248.00, *p* = 2.88 × 10<sup>−68</sup>), injection-site reactions (**ROR = 235.97**), and arthralgia (**ROR = 30.43**), versus an inverted negative gastrointestinal control (**ROR = 0.55**); ClinicalTrials.gov v2 documents **72 verified PKU/SLC6A19 trials** (including 9 SLC6A19 inhibitor trials). Open Targets v4 documents heterozygous LoF tolerance for `SLC6A19` (**LOEUF = 1.2014**, pLI = 8.58 × 10<sup>−23</sup>, alongside benign biallelic Hartnup genetics) versus strong X-linked constraint on `ACE2` (**pLI = 1.0000** vs. X-linked `CLTRN` **LOEUF = 1.3444**) and modest constraint on CNS paralog `SLC6A15` (**LOEUF = 0.6446**).
- **Peripherally Restricted Analog Hypotheses:** Eight unsynthesized, unassayed in silico proposals (`SLCA-01`–`04` on `36XI`; `SLCB-01`–`04` on `9KXT`; 0 PAINS, 0 Brenk, 0 Lipinski violations) elevate TPSA to **97.11–138.78 Å²**, lower Series A CNS MPO below 4.0 (**3.68–3.93**), achieve **0 post-refit clashes**, and retain **9–24 inward-open `9LSZ` clashes**.

## Repository Contents

| File | Description |
| :--- | :--- |
| `SLC6A19_Allosteric_Inhibition_Preprint.md` / `.pdf` | Full manuscript preprint (Markdown source & compiled PDF) |
| `pdb_slc6a19_allosteric_sasa.py` | 14-structure mmCIF parser, 160/960-pt Shrake–Rupley SASA, gating RMSD, partner BSA, ClinVar 3D mapper |
| `validate_slc6a19_analogs_rdkit.py` | RCSB/PubChem benchmark audit & 200-conformer ETKDGv3/MMFF94/Kabsch 3D validation of 8 analog hypotheses |
| `faers_pku_safety_analysis.py` | Case-complete PKU-stratified & global OpenFDA FAERS disproportionality + FDA label audit |
| `clinical_genetics_slc6a19_audit.py` | Deduplicated ClinicalTrials.gov v2 PKU/SLC6A19 pipeline & Open Targets v4 genetic constraint |
| `make_slc6a19_figures.py` | Generates all four 300-DPI publication figures (`figures/Figure1`–`Figure4.png`) from tracked CSVs/JSONs |
| `build_pdf.py` | Compiles Markdown preprint to PDF via headless Chrome and renders verification PNGs |
| `slc6a19_*.csv`, `faers_pku_*.csv`, `*.json` | Tracked empirical data tables and forensics audit records |

## Standalone Reproduction

All scripts are 100% portable (zero hardcoded local paths) and cache live downloads in `.cache/`:

```bash
uv run --python 3.12 --with rdkit --with numpy --with scipy --with pandas \
  --with matplotlib --with pillow --with markdown --with pymupdf --with certifi --with requests \
  python pdb_slc6a19_allosteric_sasa.py

uv run --python 3.12 --with rdkit --with numpy --with scipy --with pandas \
  --with matplotlib --with pillow --with markdown --with pymupdf --with certifi --with requests \
  python validate_slc6a19_analogs_rdkit.py

uv run --python 3.12 --with requests --with certifi python faers_pku_safety_analysis.py
uv run --python 3.12 --with requests --with certifi python clinical_genetics_slc6a19_audit.py
uv run --python 3.12 --with rdkit --with numpy --with matplotlib --with pillow python make_slc6a19_figures.py
uv run --python 3.12 --with markdown --with pymupdf python build_pdf.py
```

## License

MIT License (see [LICENSE](LICENSE)). All proposed chemical analogs are unassayed in silico hypotheses; this repository is strictly for academic structural bioinformatics and retrospective pharmacovigilance research and does not provide clinical advice or wet-lab synthesis protocols.
