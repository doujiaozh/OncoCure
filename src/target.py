import json
import os
import subprocess
import sys
import numpy as np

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
os.makedirs('work', exist_ok=True)
open('work/rec_raw.pdb', 'w').write('\n'.join(r) + '\nEND\n')
c = np.array(c)
cent = c.mean(axis=0)
exe = os.path.join(os.path.dirname(sys.executable), 'mk_prepare_receptor.exe')
subprocess.run([exe, '--read_pdb', 'work/rec_raw.pdb', '-o', 'work/rec', '-p', '-v', '--box_center', *[f'{x:.3f}' for x in cent], '--box_size', '22', '22', '22', '--compute_charges', '--charge_model', 'gasteiger', '--allow_bad_res'], check=True)
json.dump({'cancer': 'pancreatic ductal adenocarcinoma', 'geo': 'GSE62452', 'gene': 'MMP7', 'uniprot': 'P09237', 'pdb': '1MMQ', 'resolution': 1.9, 'ligand': 'RRS', 'box_center': [round(float(x), 3) for x in cent], 'box_size': [22, 22, 22]}, open('out/target.json', 'w'), indent=2)
print(cent)
