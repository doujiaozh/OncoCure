from rdkit import Chem
from rdkit.Chem import AllChem
s = 'CC(C)C[C@H](CC(=O)NO)C(=O)N[C@H]1Cc2cn(c3c2cccc3)CCCCCCNC1=O'
m = Chem.AddHs(Chem.MolFromSmiles(s))
AllChem.EmbedMolecule(m, randomSeed=42)
AllChem.MMFFOptimizeMolecule(m)
w = Chem.SDWriter('work/rrs.sdf')
w.write(m)
w.close()
print(Chem.MolToSmiles(m), m.GetNumAtoms())
