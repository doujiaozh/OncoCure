import concurrent.futures as cf
import time
import pandas as pd
from docklib import dock

d = pd.read_csv('out/dock_list.csv')
rows = []
def f(r):
    t = time.time()
    cid, s = r
    _, a, b = dock(s, cid, 8, int(cid[2:]) + 17, 20000)
    return {'cid': cid, 'smi': s, 'vina': a, 'out': b if a is not None else '', 'err': '' if a is not None else str(b), 'sec': round(time.time() - t, 1)}
if __name__ == '__main__':
    with cf.ProcessPoolExecutor(max_workers=4) as ex:
        for r in ex.map(f, zip(d.cid, d.smi)):
            print(r, flush=True)
            rows.append(r)
    z = pd.DataFrame(rows)
    z.to_csv('out/docking_raw.csv', index=False)
    print(z.vina.notna().sum(), 'of', len(z), 'docked')
