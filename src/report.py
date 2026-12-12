import os
import numpy as np
import pandas as pd
from rdkit import Chem
from rdkit.Chem import Draw, AllChem, DataStructs
from rdkit import RDLogger

RDLogger.DisableLog('rdApp.*')
d = pd.read_csv('out/dock_list.csv').rename(columns={'score': 'admet'})
r = pd.read_csv('out/docking_raw.csv')
z = d.merge(r[['cid', 'vina', 'sec', 'out']], on='cid', how='inner')
if os.path.exists('out/top10_refined.csv'):
    q = pd.read_csv('out/top10_refined.csv')
    z = z.merge(q[['cid', 'vina_e16']], on='cid', how='left')
    z['vina'] = z.vina_e16.fillna(z.vina)
z = z[z.vina.notna()].copy()
z = z[~z.smi.str.contains(r'\[SH\]|\[CH\]', regex=True)].copy()
if os.path.exists('out/zn.csv'):
    q = pd.read_csv('out/zn.csv')
    z = z.merge(q, on='cid', how='left')
    z = z[z.zn >= 1.9].copy()
z['le'] = -z.vina / z.nheavy
z = z.sort_values(['vina', 'le'], ascending=[True, False]).reset_index(drop=True)
z['rank'] = np.arange(1, len(z) + 1)
ref = pd.read_csv('data/chembl_mmp7.csv').dropna(subset=['smi'])
rf = []
ri = []
for s in ref.smi:
    m = Chem.MolFromSmiles(s)
    if m is not None:
        rf.append(AllChem.GetMorganFingerprintAsBitVect(m, 2, 2048))
        ri.append(s)
fp = [AllChem.GetMorganFingerprintAsBitVect(Chem.MolFromSmiles(s), 2, 2048) for s in z.smi]
nn = []
for q in fp:
    v = DataStructs.BulkTanimotoSimilarity(q, rf)
    k = int(np.argmax(v))
    nn.append((ri[k], float(v[k])))
z['nn_smi'] = [x[0] for x in nn]
z['nn_tanimoto'] = [x[1] for x in nn]
z.to_csv('out/docking.csv', index=False)
t = z.head(10).copy()
t.to_csv('out/top10.csv', index=False)
cols = ['rank', 'cid', 'smi', 'mw', 'logp', 'hbd', 'hba', 'tpsa', 'rb', 'qed', 'sa', 'vina', 'le', 'zn', 'hERG', 'AMES', 'DILI', 'Bioavailability_Ma', 'Solubility_AqSolDB', 'toxmax', 'nn_tanimoto']
print(t[cols].to_string(index=False))
try:
    c = pd.read_csv('out/control.csv')
    cs = float(c.vina.iloc[0])
except Exception:
    cs = None
ms = []
for s in t.smi:
    ms.append(Chem.MolFromSmiles(s))
leg = [f'#{int(rk)} {sc:.2f} kcal/mol' for rk, sc in zip(t['rank'], t['vina'])]
img = Draw.MolsToGridImage(ms, molsPerRow=2, subImgSize=(520, 380), legends=leg, useSVG=False)
img.save('out/top10.png')
with open('out/top10.md', 'w', encoding='utf-8') as f:
    f.write('# OncoCure Top-10 PDAC / MMP7 Candidates\n\n')
    f.write('Target: MMP7 (matrilysin, UniProt P09237); structure: PDB 1MMQ (1.90 A, hydroxamate inhibitor RRS, catalytic Zn).\n\n')
    f.write('Expression discovery: GEO GSE62452, 69 pancreatic ductal adenocarcinoma vs 61 adjacent non-tumor samples, GPL6244; Welch t-test, Benjamini-Hochberg FDR. MMP7: log2FC 1.201, q=3.57e-4 (rank 3965 of 20,003 genes).\n\n')
    f.write('Molecules: target-focused SMILES LSTM trained on 812 ChEMBL CHEMBL4073 MMP7 bioactivities plus 3,311 approved drugs; 6,144 sampled; RDKit/ADMET-AI filters; 72 diverse molecules docked with AutoDock Vina 1.2.7; 64 retained after removal of hypervalent/radical SMILES; 59 retained after zinc-clash filtering. Top-10 values are exhaustiveness-16 rescoring; the full table uses the fast screen.\n\n')
    if cs is not None:
        cf = float(c.vina_fast.iloc[0]) if 'vina_fast' in c else cs
        f.write(f'Positive control CHEMBL418292 (MMP7 IC50 1.6 nM): Vina {cs:.2f} kcal/mol at exhaustiveness 16 (fast screen {cf:.2f}); crystal RRS rescoring: -6.52 kcal/mol.\n\n')
    f.write('| Rank | ID | SMILES | MW | LogP | HBD | HBA | TPSA | RotB | QED | SA | Vina (kcal/mol) | LE | Zn (A) | hERG | AMES | DILI | F(%) | Solubility | ToxMax | NN Tanimoto |\n')
    f.write('|---:|---|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|\n')
    for _, x in t.iterrows():
        f.write(f'| {int(x["rank"])} | {x.cid} | `{x.smi}` | {x.mw:.1f} | {x.logp:.2f} | {int(x.hbd)} | {int(x.hba)} | {x.tpsa:.1f} | {int(x.rb)} | {x.qed:.3f} | {x.sa:.2f} | {x["vina"]:.2f} | {x["le"]:.3f} | {x.zn:.2f} | {x.hERG:.2f} | {x.AMES:.2f} | {x.DILI:.2f} | {x.Bioavailability_Ma:.2f} | {x.Solubility_AqSolDB:.2f} | {x.toxmax:.2f} | {x.nn_tanimoto:.2f} |\n')
    f.write('\n![Top-10](top10.png)\n\n')
    f.write('## Interpretation\n\n')
    f.write('Scores are AutoDock Vina affinities, not experimental free energies. Lower is better. LE = -Vina score / heavy atom count. Zn (A) is the minimum distance from any ligand heavy atom to the two receptor zinc ions; poses below 1.9 A were rejected as steric clashes. hERG/AMES/DILI and F(%) are ADMET-AI predictions; ToxMax is the maximum predicted probability across AMES, hERG, DILI, ClinTox, carcinogenicity, NR-AR, NR-ER, SR-p53 and SR-MMP. All shortlisted molecules passed PAINS/Brenk/NIH alerts, QED >= 0.35, SA <= 4.5, and the ADMET thresholds encoded in src/filter.py.\n\n')
    f.write('MMP7 survival association in the same 65 survival-annotated GSE62452 tumors was not significant (log-rank p=0.356, HR=1.14); the target case rests on differential expression, known PDAC invasion biology, and the 1MMQ ligand-bound structure, not on prognostic value.\n')
print('wrote', len(z), 'docked', len(t), 'top')
