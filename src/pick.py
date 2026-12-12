import pandas as pd
from rdkit import Chem
from rdkit.Chem.Scaffolds import MurckoScaffold

x = pd.read_csv('out/candidates_all.csv')
x = x.loc[:, ~x.columns.duplicated()]
y = x[x['pass'] == True].sort_values('score', ascending=False).copy()
y['scaf'] = [Chem.MolToSmiles(MurckoScaffold.GetScaffoldForMol(Chem.MolFromSmiles(s))) for s in y.smi]
sel = []
for s, g in y.groupby('scaf', sort=False):
    sel.append(g.sort_values('score', ascending=False).iloc[0].to_dict())
z = pd.DataFrame(sel).sort_values('score', ascending=False)
if len(z) < 72:
    rest = y[~y.smi.isin(z.smi)].sort_values('score', ascending=False)
    z = pd.concat([z, rest.head(72 - len(z))], ignore_index=True)
z = z.head(72).reset_index(drop=True)
z['cid'] = [f'OC{i + 1:03d}' for i in range(len(z))]
z.to_csv('out/dock_list.csv', index=False)
print(len(y), len(z))
print(z[['cid', 'smi', 'mw', 'logp', 'qed', 'sa', 'score', 'toxmax', 'Bioavailability_Ma', 'Solubility_AqSolDB']].head(20).to_string(index=False))
