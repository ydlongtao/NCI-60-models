import numpy as np
from rdkit import Chem, DataStructs, RDLogger
from rdkit.Chem import Descriptors, rdFingerprintGenerator
from rdkit.Chem.MolStandardize import rdMolStandardize as std
from rdkit.Chem.Scaffolds import MurckoScaffold

RDLogger.DisableLog('rdApp.warning')
NAMES = ('MolWt MolLogP MolMR TPSA LabuteASA NumHDonors NumHAcceptors '
         'NumRotatableBonds RingCount NumAromaticRings NumSaturatedRings '
         'NumAliphaticRings FractionCSP3 HeavyAtomCount NHOHCount NOCount '
         'NumHeteroatoms NumAromaticHeterocycles NumAromaticCarbocycles '
         'NumAliphaticCarbocycles NumAliphaticHeterocycles NumSaturatedHeterocycles '
         'NumSaturatedCarbocycles Kappa1 Kappa2 Kappa3 Chi0v Chi1v Chi2v '
         'Chi3v Chi4v HallKierAlpha').split()
NAMES += [n for n,f in Descriptors.descList if n.startswith(('fr_', 'SlogP_VSA','SMR_VSA','PEOE_VSA'))]
FUNCS = [getattr(Descriptors,n) for n in NAMES]
GEN = rdFingerprintGenerator.GetMorganGenerator(radius=2,fpSize=2048)
UNCHARGE = std.Uncharger()
from rdkit.Chem.SaltRemover import SaltRemover
REMOVER = SaltRemover()

def parent(text):
    m = Chem.MolFromSmiles(text)
    if m is None or not m.GetNumAtoms():
        raise ValueError('invalid_smiles')
    m = REMOVER.StripMol(std.Cleanup(m),dontRemoveEverything=True)
    if len(Chem.GetMolFrags(m)) != 1:
        raise ValueError('unresolved_mixture')
    if not any(a.GetAtomicNum()==6 for a in m.GetAtoms()):
        raise ValueError('no_organic_parent')
    m = UNCHARGE.uncharge(m)
    return Chem.MolToSmiles(m)

def scaffold(m):
    return MurckoScaffold.MurckoScaffoldSmiles(mol=m,includeChirality=False) or 'ACYCLIC'

def descriptors(m):
    vals = np.array([fn(m) for fn in FUNCS], dtype=float)
    vals[~np.isfinite(vals)] = np.nan
    return vals
