import os
import re
import subprocess
from rdkit import Chem
from rdkit.Chem import AllChem
from meeko import MoleculePreparation, PDBQTWriterLegacy

V = os.path.abspath('bin/vina.exe')
R = os.path.abspath('work/rec.pdbqt')
C = (49.560, -37.327, 46.509)
S = (22.0, 22.0, 22.0)

def prep(smi, i, seed=42):
    m = Chem.MolFromSmiles(smi)
    m = Chem.AddHs(m)
    if AllChem.EmbedMolecule(m, randomSeed=seed) != 0:
        return None
    AllChem.MMFFOptimizeMolecule(m, maxIters=300)
    p = MoleculePreparation()
    z = p.prepare(m)
    s, ok, e = PDBQTWriterLegacy.write_string(z[0])
    if not ok:
        return None
    f = os.path.abspath(f'work/ligs/{i}.pdbqt')
    os.makedirs(os.path.dirname(f), exist_ok=True)
    open(f, 'w').write(s)
    return f

def dock(smi, i, exh=8, seed=42, max_evals=20000):
    f = prep(smi, i, seed)
    if f is None:
        return i, None, 'prep'
    o = os.path.abspath(f'work/dock/{i}.pdbqt')
    os.makedirs(os.path.dirname(o), exist_ok=True)
    c = [V, '--receptor', R, '--ligand', f, '--center_x', str(C[0]), '--center_y', str(C[1]), '--center_z', str(C[2]), '--size_x', str(S[0]), '--size_y', str(S[1]), '--size_z', str(S[2]), '--exhaustiveness', str(exh), '--max_evals', str(max_evals), '--num_modes', '3', '--cpu', '1', '--seed', str(seed), '--out', o]
    r = subprocess.run(c, capture_output=True, text=True, encoding='utf-8', errors='replace', timeout=300)
    m = re.search(r'\n\s+1\s+(-?\d+\.\d+)', r.stdout or '')
    if not m:
        return i, None, (r.stderr or r.stdout)[-300:]
    return i, float(m.group(1)), o
