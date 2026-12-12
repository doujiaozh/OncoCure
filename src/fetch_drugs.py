import requests
import pandas as pd

rows = []
for off in range(0, 5000, 1000):
    r = requests.get('https://www.ebi.ac.uk/chembl/api/data/molecule.json', params={'max_phase': 4, 'limit': 1000, 'offset': off}, timeout=120)
    j = r.json()
    for m in j.get('molecules', []):
        s = (m.get('molecule_structures') or {}).get('canonical_smiles')
        if s and m.get('molecule_type') == 'Small molecule':
            rows.append({'id': m['molecule_chembl_id'], 'smi': s, 'src': 'drug'})
    if not j['page_meta'].get('next'):
        break
df = pd.DataFrame(rows).drop_duplicates('smi')
df.to_csv('data/chembl_drugs.csv', index=False)
print(len(df))
print(df.head(5).to_string(index=False))
