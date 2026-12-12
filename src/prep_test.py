import numpy as np
from rdkit import Chem

p = 'data/1MMQ.pdb'
L = open(p).read().splitlines()
r = []
c = []
for x in L:
    if x.startswith('ATOM') and x[21] == 'A':
        r.append(x)
    elif x.startswith('HETATM') and x[17:20].strip() == 'ZN':
        r.append(x)
    elif x.startswith('HETATM') and x[17:20].strip() == 'RRS':
        c.append([float(x[30:38]), float(x[38:46]), float(x[46:54])])
open('work/rec_raw.pdb', 'w').write('\n'.join(r) + '\nEND\n')
c = np.array(c)
print(c.mean(axis=0), c.min(axis=0), c.max(axis=0), len(c))
open('work/box.txt', 'w').write(' '.join(f'{x:.3f}' for x in c.mean(axis=0)))
