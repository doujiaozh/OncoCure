import os
import subprocess
import sys
import requests

u = {
    'data/GSE62452_series_matrix.txt.gz': 'https://ftp.ncbi.nlm.nih.gov/geo/series/GSE62nnn/GSE62452/matrix/GSE62452_series_matrix.txt.gz',
    'data/GPL6244.annot.gz': 'https://ftp.ncbi.nlm.nih.gov/geo/platforms/GPL6nnn/GPL6244/annot/GPL6244.annot.gz',
    'data/1MMQ.pdb': 'https://files.rcsb.org/download/1MMQ.pdb',
}
os.makedirs('data', exist_ok=True)
for f, uu in u.items():
    if os.path.exists(f) and os.path.getsize(f) > 1000:
        continue
    r = requests.get(uu, stream=True, timeout=600)
    r.raise_for_status()
    with open(f, 'wb') as h:
        for b in r.iter_content(1 << 20):
            h.write(b)
    print(f, os.path.getsize(f), flush=True)
if not os.path.exists('data/chembl_mmp7.csv'):
    subprocess.run([sys.executable, 'src/fetch_chem.py'], check=True)
if not os.path.exists('data/chembl_drugs.csv'):
    subprocess.run([sys.executable, 'src/fetch_drugs.py'], check=True)
