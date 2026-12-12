import gzip
import re

p = 'data/GSE62452_series_matrix.txt.gz'
f = gzip.open(p, 'rt', errors='replace')
L = f.readlines()
t = [x.strip().strip('"') for x in [z for z in L if z.startswith('!Sample_title')][0].strip().split('\t')[1:]]
c = [x.strip().strip('"') for x in [z for z in L if z.startswith('!Sample_characteristics_ch1') and 'tissue:' in z][0].strip().split('\t')[1:]]
print(len(t), len(c))
for i, (a, b) in enumerate(zip(t, c)):
    print(i, a, b)
