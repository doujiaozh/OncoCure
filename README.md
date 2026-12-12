# OncoCure

Local, reproducible, structure-based generative drug-discovery pipeline for pancreatic ductal adenocarcinoma (PDAC). The current run targets MMP7 / matrilysin.

## Results

- GEO GSE62452: 69 PDAC tumors vs 61 adjacent non-tumor samples, GPL6244, 20,003 collapsed genes.
- MMP7: log2FC 1.201, Welch p=7.07e-5, BH q=3.57e-4. It is not the top DEG; it was chosen because it has a 1.90 A inhibitor-bound structure (PDB 1MMQ), a catalytic zinc, and a well-defined S1' pocket. Higher-ranked DEGs TMPRSS4, CTSE, and LAMC2 lack ligand-bound small-molecule structures.
- 4,096 LSTM samples plus 2,048 low-temperature samples; 1,292 unique; 383 passed physicochemical filters; 91 passed ADMET-AI filters; 72 were docked; 64 remained after removing hypervalent/radical SMILES; 59 remained after rejecting poses with <1.9 A contacts to the catalytic zinc.
- Positive control CHEMBL418292 (MMP7 IC50 1.6 nM): -6.46 kcal/mol at exhaustiveness 16. Crystal RRS rescoring: -6.52 kcal/mol.
- Top candidate OC044: -8.43 kcal/mol, LE 0.301, hERG 0.58, AMES 0.08, DILI 0.19, F 0.73, solubility -3.22.

## Deliverables

- `out/top10.md` — ranked report with methods and caveats.
- `out/top10.csv` — top-10 table.
- `out/docking.csv` — all 64 docked candidates with properties, ADMET endpoints, and Vina scores.
- `out/top10.png` — 2D structures.
- `out/deg.csv` — differential expression table.
- `out/survival.csv` — log-rank tests for selected targets.
- `out/target.json` — target and docking-box metadata.
- `work/dock/` and `work/refine/` — Vina poses.

## Data

- GEO: https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE62452
- Platform GPL6244: https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GPL6244
- PDB 1MMQ: https://www.rcsb.org/structure/1MMQ
- ChEMBL MMP7 target CHEMBL4073: https://www.ebi.ac.uk/chembl/target_report_card/CHEMBL4073/
- ADMET-AI: https://github.com/swansonk14/admet_ai
- AutoDock Vina 1.2.7: https://github.com/ccsb-scripps/AutoDock-Vina

## Run

Windows, Python 3.12. The prepared environment is `.venv312`.

```powershell
cd F:\Code\OncoCure
.\.venv312\Scripts\python.exe run.py
```

The pipeline downloads GEO/PDB/ChEMBL data, computes DEGs, prepares the receptor, trains the SMILES LSTM, samples and filters molecules, docks 72 candidates, runs the positive control, writes the report, and rescored the top 10 at higher exhaustiveness.

## Caveats

Vina affinities are scoring-function approximations, not experimental binding free energies. ADMET-AI outputs are model predictions. No molecular dynamics, free-energy perturbation, or wet-lab validation was performed. MMP7 overexpression is significant but its overall-survival association in the 65 annotated GSE62452 tumors is not (log-rank p=0.356, HR=1.14). The top-10 list is a prioritization set for synthesis and assay, not a claim of clinical efficacy.
