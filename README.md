# T. cruzi phenotypic bioactivity in ChEMBL 37 — code and data for Figure 1 and the Supplementary Information

This repository reproduces **only** the analyses shown in the manuscript:

| Manuscript item | File(s) produced |
|---|---|
| **Figure 1** – distribution of pIC50/pEC50 for compounds tested against *T. cruzi* in whole-parasite assays, by parasite stage | `results/figures/Figure1_pAct_distribution_by_stage.{pdf,tif,png}` · numbers: `results/tables/Figure1_summary_by_stage.csv` · source data: `results/tables/Figure1_source_data_compound_level.csv` |
| **Supplementary Information: Scaffold analysis** (Tables S1–S5, Figures S1–S2, text) | `results/supplement/Supplementary_scaffold_analysis.docx` · `results/tables/Table_S1…S5_*.csv` |
| **Figure S1** – cumulative scaffold coverage | `results/figures/FigureS1_scaffold_coverage.{pdf,png}` |
| **Figure S2** – compounds measured in both amastigote and circulating-trypomastigote assays | `results/figures/FigureS2_paired_amastigote_vs_circulating.{pdf,tif,png}` · source data: `results/tables/FigureS2_source_data.csv` |
| Every number quoted in the text (counts, medians, percentages, …) | `results/tables/key_numbers.csv`, `results/tables/flow_of_records.csv` |
| Audit of the parasite-stage assignment (one row per assay) | `results/tables/assay_stage_assignment.csv` |

## Quick start

```bash
git clone tcruzi-chembl-stage-analysis
cd tcruzi-chembl-stage-analysis
python3 -m venv .venv && source .venv/bin/activate
pip install -r requirements-tested.txt      # or requirements.txt for newer versions
./run_all.sh                                 # ~20 s: regenerates everything in results/
python3 src/verify_reproducibility.py        # re-runs in a temp folder and compares with the stored tables
```

The pipeline is deterministic (fixed seed `20261117` for the cluster bootstrap). Tables are compared numerically; figures are regenerated
but not compared byte-by-byte because PNG/PDF/TIFF metadata depend on the matplotlib version.

## Data provenance

* Source: ChEMBL release **37**, web-interface export, accessed **17 November 2026**.
* Filters applied in the web interface: **target = *Trypanosoma cruzi* (CHEMBL368)**; **activity types IC50 and EC50**; no other filters.
* File: `data/raw/DOWNLOAD-33Iu5_5DVmDWpMou6TSNVfTLjotb5gghERmtrP7Ci2w_eq_.tsv` — 18,413 rows × 49 columns, unmodified. SHA-256 in `data/raw/SHA256SUMS.txt`
  (checked by `verify_reproducibility.py`).
* ChEMBL is distributed under CC BY-SA 3.0; please cite ChEMBL when reusing the data (Zdrazil *et al.*, *Nucleic Acids Res.* 2024, 52, D1180–D1192).

## What the pipeline does (`src/tcruzi_pipeline.py`)

1. **Exclusions.** Host-cell cytotoxicity counter-screen rows (GSK H9c2 imaging) and *in vivo* rows (mg/kg, mouse model, treated day, intraperitoneal, "disease model").
2. **Values.** nM kept; µg/mL converted to nM with the ChEMBL molecular weight. pAct = 9 − log10(nM). IC50 and EC50 are analysed together.
   Censored values (`>`, `>=`, `<`) and rows without a numeric value are excluded; blank relation with numeric value is treated as "=". ChEMBL "Outside typical range" values are kept.
3. **Parasite stage** is inferred with regular expressions on the free-text `Assay Description` (the `BAO Label` does not discriminate stage):
   * *Amastigote* — "amastigote" in the description, GSK imaging read-outs, and trypomastigote assays in host cells with an intracellular read-out (the trypomastigote being the infecting inoculum).
   * *Circulating trypomastigote* — trypomastigote/bloodstream stage without host cell. Also assays described as "infected in…" but read on **free parasites** (blood of infected mice; or ≤ 48 h assays counted directly by Neubauer chamber, haemocytometer, Pizzi-Brener, motility or lysis, without intracellular read-out keywords), reassigned by a heuristic rule (`reclassified_free_flag`). One mouse-blood assay is assigned by inference.
   * *Epimastigote* — "epimastigote" in the description.
   * Records without stage (host cell only / no information) and mixed-stage cell assays are not part of Figure 1.
4. **One value per compound and stage** = median pAct of its measurements. Medians and interquartile ranges are computed on the pAct scale and back-transformed to µM.
   A compound measured in several stages contributes one value to each (6,217 unique compounds; 7,117 compound–stage values).
5. **Scaffolds** (RDKit): largest fragment, Bemis–Murcko scaffold; acyclic or unparsable structures are single-compound clusters.
   Diversity metrics, Jaccard overlap, **cluster bootstrap** (scaffolds resampled; 5,000 resamples), restriction to scaffolds shared by the three stages, and paired comparisons (Spearman, ΔpAct, Wilcoxon).

## Known limitations

* Stage assignment is heuristic (text mining of assay descriptions) and has **not** been audited manually in full; `results/tables/assay_stage_assignment.csv` lists every assay and its assigned category for inspection.
* Assays differ in strain, host cell, exposure time, read-out and laboratory; the bootstrap intervals do not model laboratory/assay dependence.
* Censored values are excluded, so the proportion of inactive compounds is underestimated.

## Repository layout

```
data/raw/            unmodified ChEMBL export + SHA-256
src/                 tcruzi_pipeline.py (analysis), build_supplement.py (docx), verify_reproducibility.py
results/tables/      all tables and source data (csv)
results/figures/     Figure 1, S1, S2 (png; pdf; tif 600 dpi RGB for Figures 1 and S2)
results/supplement/  Supplementary_scaffold_analysis.docx
docs/figure_captions.md
run_all.sh           one-command reproduction
```

## Use of generative AI

The analysis code and parts of the manuscript text were developed with the assistance of Claude (Claude Sonnet 5.5, Anthropic; claude.ai, November 2026).
The authors defined the analytical design, reviewed and executed the code, verified the outputs and take full responsibility for the content.

## Citation and licence

Code: MIT (see `LICENSE`). Please cite the manuscript `Not published yet` and this repository (`CITATION.cff`; archived at Zenodo: `10.5281/zenodo.24591979`).
Contact: `Alan Talevi, atalevi@biol.unlp.edu.ar`.
