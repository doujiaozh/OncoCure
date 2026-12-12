import subprocess
from rdkit import Chem
from rdkit.Chem import AllChem
from meeko import MoleculePreparation, PDBQTWriterLegacy

L = [x for x in open('data/1MMQ.pdb').read().splitlines() if x.startswith('HETATM') and x[17:20].strip() == 'RRS']
b = '\n'.join(L) + '\nEND\n'
m = Chem.MolFromPDBBlock(b, sanitize=False, removeHs=False)
t = Chem.MolFromSmiles('CC(C)C[C@H](CC(=O)NO)C(=O)N[C@H]1Cc2cn(c3c2cccc3)CCCCCCNC1=O')
m = AllChem.AssignBondOrdersFromTemplate(t, m)
m = Chem.AddHs(m, addCoords=True)
Chem.SanitizeMol(m)
p = MoleculePreparation()
z = p.prepare(m)
s, ok, e = PDBQTWriterLegacy.write_string(z[0])
open('work/crystal.pdbqt', 'w').write(s)
print(m.GetNumAtoms(), ok, e)
r = subprocess.run(['bin/vina.exe', '--receptor', 'work/rec.pdbqt', '--ligand', 'work/crystal.pdbqt', '--score_only', '--autobox', '--cpu', '4'], capture_output=True, text=True)
print(r.stdout[-1500:])
print(r.stderr[-500:])
