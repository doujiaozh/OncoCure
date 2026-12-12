import io
import requests
import pandas as pd

base = 'https://www.ebi.ac.uk/chembl/api/data/activity.json'
rows = []
for t in ['IC50', 'Ki']:
    off = 0
    while True:
        r = requests.get(base, params={'target_chembl_id': 'CHEMBL4073', 'standard_type': t, 'limit': 1000, 'offset': off}, timeout=90)
        j = r.json()
        a = j.get('activities', [])
        rows += [{'id': x.get('molecule_chembl_id'), 'smi': x.get('canonical_smiles'), 'val': x.get('standard_value'), 'unit': x.get('standard_units'), 'typ': t} for x in a]
        if not j['page_meta'].get('next'):
            break
        off += 1000
df = pd.DataFrame(rows).dropna(subset=['smi', 'val'])
df['val'] = pd.to_numeric(df['val'], errors='coerce')
df = df.dropna(subset=['val'])
df = df[df.unit.isin(['nM', 'uM', 'M'])]
df['nm'] = df.apply(lambda x: x.val * {'nM': 1, 'uM': 1000, 'M': 1e9}[x.unit], axis=1)
df = df.sort_values('nm').drop_duplicates('id')
df.to_csv('data/chembl_mmp7.csv', index=False)
print(len(df), df.nm.min(), df.nm.max(), df.typ.value_counts().to_dict())
print(df.head(10)[['id', 'nm', 'smi']].to_string(index=False))
