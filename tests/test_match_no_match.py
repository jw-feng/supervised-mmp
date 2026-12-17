from rdkit import Chem

from mmp_scaffold.match import find_scaffold_matches
from mmp_scaffold.scaffold import Scaffold


def _cno_scaffold():
    mol = Chem.MolFromSmiles("CNO")
    mol.GetAtomWithIdx(0).SetAtomMapNum(1)
    mol.GetAtomWithIdx(2).SetAtomMapNum(2)
    return Scaffold.from_mol(mol, "cno")


def test_unrelated_molecule_has_no_matches():
    scaffold = _cno_scaffold()
    target = Chem.MolFromSmiles("c1ccccc1")  # benzene, no C-N-O linkage at all

    assert find_scaffold_matches(target, scaffold) == []


def test_same_atoms_wrong_connectivity_has_no_matches():
    scaffold = _cno_scaffold()
    # Contains one C, one N, one O, but not connected as C-N-O.
    target = Chem.MolFromSmiles("CON")

    assert find_scaffold_matches(target, scaffold) == []
