"""Per-compound properties for filtering: descriptors, Lipinski Rule of 5, Rule of 3, PAINS and covalent groups.

Everything is calculated on the parent structure (the largest organic fragment), so counter-ions and
solvents in salts or solvates don't change MW, logP or charge.

Definitions (also shown in the app's tooltips):
  Rule of 5 (Lipinski 1997): MW <= 500, cLogP <= 5, H-bond donors (NH + OH) <= 5, acceptors (N + O) <= 10.
      Lipinski counted donors as the sum of NH and OH, and acceptors as the sum of N and O atoms.
  Rule of 3 (Congreve 2003): MW < 300, cLogP <= 3, H-bond donors <= 3, acceptors <= 3; optionally also
      rotatable bonds <= 3 and TPSA <= 60. Donors/acceptors: RDKit's Lipinski.NumHDonors/NumHAcceptors
      (functional-group based; N + O counting would count e.g. a nitro group as 3 acceptors).
  cLogP: Wildman-Crippen. TPSA: Ertl (N, O only). Fsp3: fraction of sp3 carbons.
  Charge: net formal charge of the parent as drawn (e.g. a carboxylate drawn as a salt counts -1).
  PAINS: the PAINS A, B and C patterns shipped with RDKit (Baell & Holloway 2010).
  Covalent groups: the SMARTS list below. Edit it here to suit your project.
"""
from __future__ import annotations

import csv
import os
import re

from rdkit import Chem, DataStructs, RDConfig
from rdkit.Chem import Crippen, Descriptors, Lipinski, rdMolDescriptors, rdSubstructLibrary
from rdkit.Chem.MolStandardize import rdMolStandardize

# ---------------------------------------------------------------- covalent groups
# Electrophilic groups that can react covalently with a protein (irreversibly, or reversibly where noted).
COVALENT_GROUPS = {
    "acrylamide": "[CX3]=[CX3]-[CX3](=O)[NX3]",
    "Michael acceptor (enone/acrylate)": "[CX3]=[CX3]-[CX3](=O)[#6,OX2H0]",  # ketones/esters, not free acids
    "vinyl sulfone/sulfonamide": "[CX3]=[CX3]-[SX4](=O)(=O)",
    "nitroalkene": "[CX3]=[CX3]-[NX3+](=O)[O-]",
    "propiolamide/ynone": "[CX2]#[CX2]-[CX3]=O",
    "alpha-halo carbonyl (e.g. chloroacetamide)": "[CX4;!$(C(F)(F))]([Cl,Br,I])[CX3]=O",
    "epoxide": "[CX4]1[OX2][CX4]1",
    "aziridine": "[CX4]1[NX3][CX4]1",
    "beta-lactam": "O=[CX3]1[NX3][CX4][CX4]1",
    "sulfonyl fluoride/fluorosulfate": "[SX4](=O)(=O)F",
    "sulfonyl/acyl chloride": "[$([SX4](=O)(=O)[Cl,Br]),$([CX3](=O)[Cl,Br])]",
    "isothiocyanate/isocyanate": "[NX2]=[CX2]=[SX1,OX1]",
    "cyanamide": "[NX3]-[CX2]#[NX1]",
    "alkyl bromide/iodide": "[CH2X4,CH3X4][Br,I]",
    "aldehyde (reversible)": "[CX3H1](=O)[#6]",
    "alpha-ketoamide (reversible)": "[CX3](=O)[CX3](=O)[NX3]",
    "boronic acid/ester (reversible)": "[BX3]([OX2])[OX2]",
}
_COVALENT = {name: Chem.MolFromSmarts(s) for name, s in COVALENT_GROUPS.items()}
assert all(p is not None for p in _COVALENT.values()), "invalid SMARTS in COVALENT_GROUPS"

# ---------------------------------------------------------------- stored properties
# Columns stored per compound, in this order. (name, numpy dtype)
FIELDS = [
    ("heavy_atoms", "int16"), ("mw", "float32"), ("logp", "float32"), ("hbd", "int16"), ("hba", "int16"),
    ("hbd_lip", "int16"), ("hba_lip", "int16"), ("rotb", "int16"), ("tpsa", "float32"),
    ("arom_rings", "int16"), ("aliph_rings", "int16"), ("fsp3", "float32"), ("charge", "int16"),
    ("ro5_violations", "int16"), ("ro3_pass", "bool"), ("ro3_ext_pass", "bool"),
    ("pains", "bool"), ("covalent", "bool"),
]

# ----------------------------------------------------- calculation (PAINS patterns prepared once per process)
_chooser = None
_pains = None      # [(name, query, query pattern fingerprint)]
_holder = None


def _init():
    """PAINS: the 480 A/B/C patterns RDKit ships (Data/Pains/wehi_pains.csv), prepared the way RDKit's
    FilterCatalog prepares them. Each is pre-screened with a pattern fingerprint before the full match;
    verified to give exactly the FilterCatalog's results, about 3x faster."""
    global _chooser, _pains, _holder
    if _chooser is None:
        _chooser = rdMolStandardize.LargestFragmentChooser(preferOrganic=True)
        _holder = rdSubstructLibrary.PatternHolder()
        _pains = []
        with open(os.path.join(RDConfig.RDDataDir, "Pains", "wehi_pains.csv")) as f:
            for smarts, reg in csv.reader(f):
                q = Chem.MergeQueryHs(Chem.MolFromSmarts(smarts))
                _pains.append((re.search(r"regId=([^>]+)", reg).group(1), q, _holder.MakeFingerprint(q)))


def compute(mol, pattern_fp=None):
    """-> (values in FIELDS order, PAINS names, covalent group names).
    pattern_fp: the molecule's substructure-screen fingerprint, if already computed (saves time)."""
    _init()
    try:
        parent = _chooser.choose(mol) if len(Chem.GetMolFrags(mol)) > 1 else mol
    except Exception:
        parent = mol
    mw = Descriptors.MolWt(parent)
    logp = Crippen.MolLogP(parent)
    hbd, hba = Lipinski.NHOHCount(parent), Lipinski.NOCount(parent)          # Lipinski's own counting
    hbd_l, hba_l = Lipinski.NumHDonors(parent), Lipinski.NumHAcceptors(parent)  # functional-group based
    rotb = rdMolDescriptors.CalcNumRotatableBonds(parent)
    tpsa = rdMolDescriptors.CalcTPSA(parent)
    ro5_viol = int(mw > 500) + int(logp > 5) + int(hbd > 5) + int(hba > 10)
    ro3 = mw < 300 and logp <= 3 and hbd_l <= 3 and hba_l <= 3
    ro3_ext = ro3 and rotb <= 3 and tpsa <= 60
    # The whole molecule's screen is valid for its parent: a pattern in the parent is in the whole molecule.
    fp = pattern_fp if pattern_fp is not None else _holder.MakeFingerprint(mol)
    pains = [name for name, q, qfp in _pains if DataStructs.AllProbeBitsMatch(qfp, fp) and parent.HasSubstructMatch(q)]
    covalent = [name for name, patt in _COVALENT.items() if parent.HasSubstructMatch(patt)]
    values = (
        parent.GetNumHeavyAtoms(), mw, logp, hbd, hba, hbd_l, hba_l, rotb, tpsa,
        rdMolDescriptors.CalcNumAromaticRings(parent), rdMolDescriptors.CalcNumAliphaticRings(parent),
        rdMolDescriptors.CalcFractionCSP3(parent), Chem.GetFormalCharge(parent),
        ro5_viol, ro3, ro3_ext, bool(pains), bool(covalent),
    )
    return values, pains, covalent
