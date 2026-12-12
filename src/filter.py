import os
import sys
import numpy as np
import pandas as pd
from rdkit import Chem
from rdkit.Chem import Descriptors, QED, AllChem, RDConfig
from rdkit.Chem.Scaffolds import MurckoScaffold
from rdkit import RDLogger

sys.path.append(os.path.join(RDConfig.RDContribDir, 'SA_Score'))
import sascorer
from admet_ai import ADMETModel

RDLogger.DisableLog('rdApp.*')
d = pd.read_csv('out/pool.csv').drop_duplicates('smi')
d = d[d.smi.notna()]
rows = []
for s in d.smi:
    m = Chem.MolFromSmiles(s)
    if m is None:
        continue
    if len(Chem.GetMolFrags(m)) != 1 or Chem.GetFormalCharge(m) != 0:
        continue
    if any(a.GetIsotope() for a in m.GetAtoms()):
        continue
    if any(a.GetAtomicNum() in (3, 11, 19, 20, 26, 29, 30, 31, 50, 82) for a in m.GetAtoms()):
        continue
    n = m.GetNumHeavyAtoms()
    mw = Descriptors.MolWt(m)
    lp = Descriptors.MolLogP(m)
    hd = Descriptors.NumHDonors(m)
    ha = Descriptors.NumHAcceptors(m)
    tp = Descriptors.TPSA(m)
    rb = Descriptors.NumRotatableBonds(m)
    rg = Descriptors.RingCount(m)
    if not (15 <= n <= 45 and 250 <= mw <= 550 and -0.5 <= lp <= 5.0 and hd <= 5 and ha <= 10 and tp <= 145 and rb <= 10 and 1 <= rg <= 5):
        continue
    rows.append({'smi': Chem.MolToSmiles(m), 'mw': mw, 'logp': lp, 'hbd': hd, 'hba': ha, 'tpsa': tp, 'rb': rb, 'rings': rg, 'nheavy': n, 'qed': QED.qed(m), 'sa': sascorer.calculateScore(m), 'fsp3': Descriptors.FractionCSP3(m)})
x = pd.DataFrame(rows).drop_duplicates('smi')
print('descriptor pass', len(x), flush=True)
if len(x) == 0:
    raise SystemExit('no descriptor-passing molecules')
model = ADMETModel()
p = model.predict(smiles=x.smi.tolist())
p = p.reset_index(drop=True)
x = pd.concat([x.reset_index(drop=True), p], axis=1)
tox = ['AMES', 'hERG', 'DILI', 'ClinTox', 'Carcinogens_Lagunin', 'NR-AR', 'NR-ER', 'SR-p53', 'SR-MMP']
x['toxmax'] = x[tox].max(axis=1)
x['toxmean'] = x[tox].mean(axis=1)
x['safety'] = 1 - x.toxmax
x['score'] = 0.30 * x.qed + 0.20 * x.safety + 0.15 * x.Bioavailability_Ma + 0.15 * (1 - x.AMES) + 0.10 * np.clip((x.Solubility_AqSolDB + 6) / 4, 0, 1) + 0.10 * np.clip((5 - x.sa) / 3, 0, 1)
x['pass'] = (x.PAINS_alert == 0) & (x.BRENK_alert <= 2) & (x.NIH_alert <= 2) & (x.qed >= 0.35) & (x.sa <= 4.5) & (x.AMES < 0.5) & (x.hERG < 0.6) & (x.DILI < 0.75) & (x.toxmax < 0.8) & (x.Bioavailability_Ma > 0.25) & (x.Solubility_AqSolDB > -5.8)
y = x[x['pass']].sort_values('score', ascending=False)
print('admet pass', len(y), flush=True)
if len(y) < 72:
    y = x.sort_values('score', ascending=False).head(72)
y.to_csv('out/candidates_all.csv', index=False)
y = y.copy()
y['scaf'] = [Chem.MolToSmiles(MurckoScaffold.GetScaffoldForMol(Chem.MolFromSmiles(s))) for s in y.smi]
sel = []
for s, g in y.groupby('scaf', sort=False):
    sel.append(g.sort_values('score', ascending=False).iloc[0])
z = pd.DataFrame([s.to_dict() for s in sel]).sort_values('score', ascending=False)
if len(z) < 72:
    rest = y[~y.smi.isin(z.smi)].sort_values('score', ascending=False)
    z = pd.concat([z, rest.head(72 - len(z))], ignore_index=True)
z = z.head(72).reset_index(drop=True)
z['cid'] = [f'OC{i + 1:03d}' for i in range(len(z))]
z.to_csv('out/dock_list.csv', index=False)
print('selected', len(z), flush=True)
print(z[['cid', 'smi', 'mw', 'logp', 'qed', 'sa', 'toxmax', 'Bioavailability_Ma', 'Solubility_AqSolDB', 'score']].head(15).to_string(index=False))
