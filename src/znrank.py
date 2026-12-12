import os
import numpy as np
import pandas as pd

z = []
for x in open('work/rec.pdbqt'):
    if x.startswith('ATOM') and x[17:20].strip() == 'ZN':
        z.append([float(x[30:38]), float(x[38:46]), float(x[46:54])])
z = np.array(z)
d = pd.read_csv('out/docking.csv').sort_values('vina').head(30)
rows = []
for _, r in d.iterrows():
    p = f'work/refine/{r.cid}.pdbqt'
    if not os.path.exists(p):
        p = r.out
    a = []
    for x in open(p):
        if x.startswith(('ATOM', 'HETATM')):
            a.append([float(x[30:38]), float(x[38:46]), float(x[46:54])])
    a = np.array(a)
    dm = np.min(np.linalg.norm(a[:, None, :] - z[None, :, :], axis=2), axis=1)
    rows.append((r.cid, r.vina, round(float(dm.min()), 2), os.path.exists(f'work/refine/{r.cid}.pdbqt')))
for x in rows:
    print(x)
