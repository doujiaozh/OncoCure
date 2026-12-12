import argparse
import random
import numpy as np
import pandas as pd
import torch
import torch.nn as nn
from rdkit import Chem
from rdkit import RDLogger

RDLogger.DisableLog('rdApp.*')
p = argparse.ArgumentParser()
p.add_argument('--epochs', type=int, default=10)
p.add_argument('--n', type=int, default=5000)
p.add_argument('--temp', type=float, default=0.92)
p.add_argument('--hidden', type=int, default=256)
p.add_argument('--aug', type=int, default=2)
a = p.parse_args()
random.seed(7)
np.random.seed(7)
torch.manual_seed(7)
torch.set_num_threads(4)
d = pd.concat([pd.read_csv('data/chembl_mmp7.csv')[['smi']].assign(w=3), pd.read_csv('data/chembl_drugs.csv')[['smi']].assign(w=1)], ignore_index=True)
d = d.dropna().drop_duplicates('smi')
x = []
for s, w in zip(d.smi, d.w):
    m = Chem.MolFromSmiles(s)
    if m is None or not (10 <= m.GetNumHeavyAtoms() <= 50):
        continue
    try:
        v = Chem.MolToRandomSmilesVect(m, a.aug, randomSeed=13)
    except Exception:
        v = [Chem.MolToSmiles(m)]
    for z in v:
        if 8 <= len(z) <= 120:
            x += [z] * int(w)
random.shuffle(x)
print('seqs', len(x), 'chars', len(set(''.join(x))), flush=True)
itos = ['_', '<', '>'] + sorted(set(''.join(x)))
stoi = {c: i for i, c in enumerate(itos)}
V = len(itos)
def enc(s):
    return [stoi['<']] + [stoi[c] for c in s] + [stoi['>']]
seq = [enc(s) for s in x]
L = max(map(len, seq))
X = torch.zeros(len(seq), L, dtype=torch.long)
for i, s in enumerate(seq):
    X[i, :len(s)] = torch.tensor(s)
class M(nn.Module):
    def __init__(self):
        super().__init__()
        self.e = nn.Embedding(V, 96, padding_idx=0)
        self.r = nn.LSTM(96, a.hidden, 1, batch_first=True)
        self.o = nn.Linear(a.hidden, V)
    def forward(self, z, h=None):
        z, h = self.r(self.e(z), h)
        return self.o(z), h
net = M()
opt = torch.optim.Adam(net.parameters(), lr=1e-3)
lossf = nn.CrossEntropyLoss(ignore_index=0)
bs = 128
for ep in range(a.epochs):
    net.train()
    idx = torch.randperm(len(X))
    tot = 0
    n = 0
    for i in range(0, len(X), bs):
        b = X[idx[i:i + bs]]
        z = b[:, :-1].clone()
        y = b[:, 1:].clone()
        opt.zero_grad()
        o, _ = net(z)
        l = lossf(o.reshape(-1, V), y.reshape(-1))
        l.backward()
        nn.utils.clip_grad_norm_(net.parameters(), 5)
        opt.step()
        tot += l.item() * len(b)
        n += len(b)
    print(ep, round(tot / n, 4), flush=True)
    torch.save({'sd': net.state_dict(), 'itos': itos, 'stoi': stoi, 'hidden': a.hidden}, 'out/lstm_fast.pt')
net.eval()
out = []
with torch.no_grad():
    for _ in range((a.n + 511) // 512):
        z = torch.full((512, 1), stoi['<'], dtype=torch.long)
        h = None
        done = torch.zeros(512, dtype=torch.bool)
        s = [[] for _ in range(512)]
        for k in range(120):
            o, h = net(z, h)
            q = o[:, -1] / a.temp
            q[:, 0] = -1e9
            q[:, stoi['<']] = -1e9
            v, _ = torch.topk(q, 20)
            q[q < v[:, -1:]] = -1e9
            z = torch.multinomial(torch.softmax(q, -1), 1)
            for j in range(512):
                if not done[j]:
                    if z[j, 0].item() == stoi['>']:
                        done[j] = True
                    else:
                        s[j].append(itos[z[j, 0].item()])
            if done.all():
                break
        out += [''.join(t) for t in s]
res = []
for s in out:
    m = Chem.MolFromSmiles(s)
    if m is None:
        continue
    res.append({'smi': Chem.MolToSmiles(m), 'gen': s})
r = pd.DataFrame(res).drop_duplicates('smi')
r.to_csv('out/gen_raw.csv', index=False)
print('gen', len(out), 'valid', len(r), flush=True)
print(r.head(15).smi.to_string(index=False))
