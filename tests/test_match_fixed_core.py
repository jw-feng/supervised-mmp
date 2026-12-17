from rdkit import Chem

from mmp_scaffold.match import find_scaffold_matches
from mmp_scaffold.scaffold import Scaffold


def _cco_scaffold():
    # C0(map1) - C1(core) - O2(map2); the core carbon must stay degree-2
    # (no branching) for a match to count.
    mol = Chem.MolFromSmiles("CCO")
    mol.GetAtomWithIdx(0).SetAtomMapNum(1)
    mol.GetAtomWithIdx(2).SetAtomMapNum(2)
    return Scaffold.from_mol(mol, "cco")


def test_identical_core_matches():
    scaffold = _cco_scaffold()
    target = Chem.MolFromSmiles("CCO")

    assert find_scaffold_matches(target, scaffold) == [{1: None, 2: None}]


def test_extra_substituent_on_core_atom_is_rejected():
    scaffold = _cco_scaffold()
    # Same C-C-O skeleton, but the core carbon also carries a Cl.
    target = Chem.MolFromSmiles("CC(Cl)O")

    assert find_scaffold_matches(target, scaffold) == []


def test_extra_substituent_on_attachment_atom_is_allowed():
    scaffold = _cco_scaffold()
    # F hangs off the map1 terminus; the core carbon is untouched.
    target = Chem.MolFromSmiles("FCCO")

    assert find_scaffold_matches(target, scaffold) == [{1: "*F", 2: None}]
