import gzip
import numpy as np
import pandas as pd
from scipy import stats

m = 'data/GSE62452_series_matrix.txt.gz'
a = 'data/GPL6244.annot.gz'
g = gzip.open(m, 'rt', errors='replace')
L = g.readlines()
g.close()
j = [i for i, x in enumerate(L) if 'series_matrix_table_begin' in x][0]
t = [x.strip().strip('"') for x in L[j + 1].strip().split('\t')[1:]]
c = [x.strip().strip('"') for x in [z for z in L if z.startswith('!Sample_characteristics_ch1') and 'tissue:' in z][0].strip().split('\t')[1:]]
y = np.array([1 if 'tumor' in x.lower() and 'non-tumor' not in x.lower() else 0 for x in c])
df = pd.read_csv(m, sep='\t', skiprows=j + 1, index_col=0, compression='gzip')
df.index = df.index.astype(str)
ann = pd.read_csv(a, sep='\t', skiprows=27, compression='gzip', usecols=['ID', 'Gene symbol'], dtype=str)
ann['ID'] = ann['ID'].astype(str)
ann = ann.dropna(subset=['Gene symbol'])
ann['Gene symbol'] = ann['Gene symbol'].str.split('///').str[0].str.strip()
ann = ann[ann['Gene symbol'] != '']
mp = dict(zip(ann['ID'], ann['Gene symbol']))
df = df[df.index.isin(mp)]
df.index = [mp[x] for x in df.index]
df = df.groupby(level=0).max()
tm = df.loc[:, y == 1].mean(axis=1)
nm = df.loc[:, y == 0].mean(axis=1)
fc = tm - nm
p = np.array([stats.ttest_ind(df.loc[x, y == 1], df.loc[x, y == 0], equal_var=False).pvalue for x in df.index])
q = np.ones_like(p)
o = np.argsort(p)
r = p[o] * len(p) / np.arange(1, len(p) + 1)
r = np.minimum.accumulate(r[::-1])[::-1]
q[o] = np.clip(r, 0, 1)
res = pd.DataFrame({'gene': df.index, 'log2fc': fc.values, 'p': p, 'q': q, 'tumor': tm.values, 'normal': nm.values})
res = res.sort_values('p')
res.to_csv('out/deg.csv', index=False)
pd.set_option('display.width', 200)
print(res.head(60).to_string(index=False))
print('UP')
print(res[res.log2fc > 1].sort_values('q').head(40).to_string(index=False))
print('DOWN')
print(res[res.log2fc < -1].sort_values('q').head(20).to_string(index=False))
print(len(df), len(res), (y == 1).sum(), (y == 0).sum())
