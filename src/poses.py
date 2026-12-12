import numpy as np
import pandas as pd

z = []
for x in open('work/rec.pdbqt'):
    if x.startswith('ATOM') and x[17:20].strip() == 'ZN':
        z.append([float(x[30:38]), float(x[38:46]), float(x[46:54])])
z = np.array(z)
print('zn', z)
d = pd.read_csv('out/docking.csv').sort_values('vina').head(15)
for _, r in d.iterrows():
    a = []
    for x in open(r.out):
        if x.startswith(('ATOM', 'HETATM')):
            a.append([float(x[30:38]), float(x[38:46]), float(x[46:54])])
    a = np.array(a)
    dm = np.min(np.linalg.norm(a[:, None, :] - z[None, :, :], axis=2), axis=1)
    print(r.cid, r.vina, 'minZn', round(float(dm.min()), 2), 'n<3.5', int((dm < 3.5).sum()), 'n<5', int((dm < 5).sum()), 'cent', np.round(a.mean(0), 1))
