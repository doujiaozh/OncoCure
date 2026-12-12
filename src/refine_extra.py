import os
import re
import subprocess
import time
import pandas as pd

ids = ['OC067', 'OC026', 'OC027', 'OC038']
d = pd.read_csv('out/docking.csv').set_index('cid')
q = pd.read_csv('out/top10_refined.csv') if os.path.exists('out/top10_refined.csv') else pd.DataFrame(columns=['cid', 'vina_e16', 'sec'])
rows = q.to_dict('records')
done = set(q.cid)
for cid in ids:
    if cid in done:
        continue
    f = os.path.abspath(f'work/ligs/{cid}.pdbqt')
    o = os.path.abspath(f'work/refine/{cid}.pdbqt')
    os.makedirs(os.path.dirname(o), exist_ok=True)
    t = time.time()
    c = ['bin/vina.exe', '--receptor', 'work/rec.pdbqt', '--ligand', f, '--center_x', '49.560', '--center_y', '-37.327', '--center_z', '46.509', '--size_x', '22', '--size_y', '22', '--size_z', '22', '--exhaustiveness', '16', '--num_modes', '9', '--cpu', '4', '--seed', '101', '--out', o]
    p = subprocess.run(c, capture_output=True, text=True, encoding='utf-8', errors='replace', timeout=900)
    m = re.search(r'\n\s+1\s+(-?\d+\.\d+)', p.stdout or '')
    a = float(m.group(1)) if m else None
    rows.append({'cid': cid, 'vina_e16': a, 'sec': round(time.time() - t, 1)})
    print(rows[-1], flush=True)
    pd.DataFrame(rows).to_csv('out/top10_refined.csv', index=False)
pd.DataFrame(rows).to_csv('out/top10_refined.csv', index=False)
