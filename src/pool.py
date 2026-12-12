import pandas as pd

a = pd.read_csv('out/gen_raw.csv')
b = pd.read_csv('out/gen_low.csv')
z = pd.concat([a[['smi']], b[['smi']]]).drop_duplicates('smi')
z.to_csv('out/pool.csv', index=False)
print(len(a), len(b), len(z))
