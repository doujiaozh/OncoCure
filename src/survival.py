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
ids = [x.strip().strip('"') for x in L[j + 1].strip().split('\t')[1:]]
def ch(pref):
    return [x.strip().strip('"') for x in [z for z in L if z.startswith('!Sample_characteristics_ch1') and pref in z][0].strip().split('\t')[1:]]
tis = ch('tissue:')
sur = ch('survival months:')
sta = ch('survival status:')
df = pd.read_csv(m, sep='\t', skiprows=j + 1, index_col=0, compression='gzip')
df.index = df.index.astype(str)
ann = pd.read_csv(a, sep='\t', skiprows=27, compression='gzip', usecols=['ID', 'Gene symbol'], dtype=str).dropna()
ann['Gene symbol'] = ann['Gene symbol'].str.split('///').str[0].str.strip()
mp = dict(zip(ann.ID.astype(str), ann['Gene symbol']))
sub = df[df.index.isin(mp)].copy()
sub.index = [mp[x] for x in sub.index]
sub = sub.groupby(level=0).max()
def lr(t, e, g):
    o = np.argsort(t)
    t, e, g = np.array(t)[o], np.array(e)[o], np.array(g)[o]
    O1 = E1 = V = 0.0
    for u in np.unique(t[e == 1]):
        r = t >= u
        n1 = ((g == 1) & r).sum()
        n0 = ((g == 0) & r).sum()
        d1 = ((g == 1) & (t == u) & (e == 1)).sum()
        d0 = ((g == 0) & (t == u) & (e == 1)).sum()
        n = n1 + n0
        d = d1 + d0
        if n < 2 or d == 0:
            continue
        O1 += d1
        E1 += d * n1 / n
        V += n1 * n0 * d * (n - d) / (n * n * (n - 1))
    x = (O1 - E1) ** 2 / V
    return x, stats.chi2.sf(x, 1), O1, E1
rows = []
for gene in ['MMP7', 'TMPRSS4', 'CTSE', 'MST1R', 'LGALS3', 'LAMC2', 'CEACAM6']:
    if gene not in sub.index:
        continue
    x = []
    y = []
    z = []
    for i, s in enumerate(ids):
        if 'tumor' not in tis[i].lower() or 'non-tumor' in tis[i].lower():
            continue
        v = sur[i].replace('survival months:', '').strip()
        w = sta[i].replace('survival status:', '').strip()
        if v in ('', '?') or w in ('', '?'):
            continue
        x.append(float(v))
        z.append(float(w))
        y.append(float(sub.loc[gene, s]))
    y = np.array(y)
    g = (y > np.median(y)).astype(int)
    c, p, o, e = lr(x, z, g)
    rows.append({'gene': gene, 'n': len(y), 'events': int(sum(z)), 'median_expr': float(np.median(y)), 'chi2': c, 'p': p, 'hr_high': (o / e) if e else np.nan})
r = pd.DataFrame(rows).sort_values('p')
r.to_csv('out/survival.csv', index=False)
print(r.to_string(index=False))
