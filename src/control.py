import os
import re
import subprocess
import pandas as pd
from docklib import dock

s = 'CNC(=O)[C@@H]1Cc2ccc(cc2)OCCCC[C@H](C(=O)NO)[C@@H](CC(C)C)C(=O)N1'
i, a, b = dock(s, 'CTRL', 8, 101, 20000)
o = os.path.abspath('work/refine/CTRL.pdbqt')
os.makedirs(os.path.dirname(o), exist_ok=True)
c = ['bin/vina.exe', '--receptor', 'work/rec.pdbqt', '--ligand', b, '--center_x', '49.560', '--center_y', '-37.327', '--center_z', '46.509', '--size_x', '22', '--size_y', '22', '--size_z', '22', '--exhaustiveness', '16', '--num_modes', '9', '--cpu', '4', '--seed', '101', '--out', o]
p = subprocess.run(c, capture_output=True, text=True, encoding='utf-8', errors='replace', timeout=1200)
m = re.search(r'\n\s+1\s+(-?\d+\.\d+)', p.stdout or '')
v = float(m.group(1)) if m else None
pd.DataFrame([{'id': 'CHEMBL418292', 'smi': s, 'vina': v, 'vina_fast': a, 'out': o}]).to_csv('out/control.csv', index=False)
print(i, a, v, o)
