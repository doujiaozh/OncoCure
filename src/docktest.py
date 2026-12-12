import time
from docklib import dock

for i, s in [('aspirin', 'CC(=O)Oc1ccccc1C(=O)O'), ('rrs', 'CC(C)C[C@H](CC(=O)NO)C(=O)N[C@H]1Cc2cn(c3c2cccc3)CCCCCCNC1=O'), ('ibu', 'CC(C)Cc1ccc(cc1)C(C)C(=O)O')]:
    t = time.time()
    print(i, dock(s, i, 8), round(time.time() - t, 1), flush=True)
