from pathlib import Path
from collections import Counter
import json, hashlib
from rdkit import Chem, rdBase
from rdkit.Chem import Descriptors, Crippen, Lipinski, rdMolDescriptors, rdFMCS
ROOT = Path(__file__).resolve().parent

def read(name):
    path = ROOT / (name + '.sdf')
    mols = list(Chem.SDMolSupplier(str(path), removeHs=False))
    assert len(mols) == 1 and mols[0] is not None
    return Chem.RemoveHs(mols[0])

def describe(m):
    return dict(smiles=Chem.MolToSmiles(m, isomericSmiles=True),
        formula=rdMolDescriptors.CalcMolFormula(m),
        average_mass=round(Descriptors.MolWt(m), 3),
        monoisotopic_mass=round(Descriptors.ExactMolWt(m), 6),
        logP_crippen=round(Crippen.MolLogP(m), 3),
        TPSA=round(rdMolDescriptors.CalcTPSA(m), 2),
        HBD=Lipinski.NumHDonors(m), HBA=Lipinski.NumHAcceptors(m),
        rotatable_bonds=rdMolDescriptors.CalcNumRotatableBonds(m),
        rings=rdMolDescriptors.CalcNumRings(m),
        formal_charge=Chem.GetFormalCharge(m),
        chiral_centers=Chem.FindMolChiralCenters(m, includeUnassigned=True))

a = read('baloxavir')
p = read('baloxavir_marboxil')
# Map the complete active skeleton into the prodrug using element and bond order.
matches = p.GetSubstructMatches(a, useChirality=True, uniquify=False)
assert matches, 'Active structure does not match prodrug with specified stereochemistry'
mapping = matches[0]
extra = set(range(p.GetNumAtoms())) - set(mapping)
attachment = [(b.GetBeginAtomIdx(), b.GetEndAtomIdx(), str(b.GetBondType()))
              for b in p.GetBonds()
              if (b.GetBeginAtomIdx() in extra) != (b.GetEndAtomIdx() in extra)]
fragment = Chem.MolFragmentToSmiles(p, atomsToUse=sorted(extra), isomericSmiles=True)
out = dict(rdkit=rdBase.rdkitVersion,
    sha256={n:hashlib.sha256((ROOT/(n+'.sdf')).read_bytes()).hexdigest()
            for n in ['baloxavir','baloxavir_marboxil']},
    baloxavir=describe(a), baloxavir_marboxil=describe(p),
    active_substructure_matches=len(matches), extra_atoms=len(extra),
    extra_elements=dict(Counter(p.GetAtomWithIdx(i).GetSymbol() for i in extra)),
    attachment=[[(i,p.GetAtomWithIdx(i).GetSymbol()) for i in pair[:2]]+[pair[2]] for pair in attachment],
    extra_fragment=fragment)
print(json.dumps(out, indent=2))
