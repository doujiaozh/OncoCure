import argparse
import pandas as pd
import torch
import torch.nn as nn
from rdkit import Chem
from rdkit import RDLogger

RDLogger.DisableLog('rdApp.*')
p = argparse.ArgumentParser()
p.add_argument('--n', type=int, default=3000)
p.add_argument('--temp', type=float, default=0.65)
p.add_argument('--topk', type=int, default=10)
p.add_argument('--out', default='out/gen_low.csv')
a = p.parse_args()
torch.set_num_threads(4)
c = torch.load('out/lstm_fast.pt', weights_only=False)
itos = c['itos']
stoi = c['stoi']
V = len(itos)
class M(nn.Module):
    def __init__(self):
        super().__init__()
        self.e = nn.Embedding(V, 96, padding_idx=0)
        self.r = nn.LSTM(96, c['hidden'], 1, batch_first=True)
        self.o = nn.Linear(c['hidden'], V)
    def forward(self, z, h=None):
        z, h = self.r(self.e(z), h)
        return self.o(z), h
net = M()
net.load_state_dict(c['sd'])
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
            v, _ = torch.topk(q, a.topk)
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
r.to_csv(a.out, index=False)
print('gen', len(out), 'valid', len(r), 'unique', r.smi.nunique())
print(r.head(20).smi.to_string(index=False))
