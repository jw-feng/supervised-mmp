from rdkit import Chem

from mmp_scaffold.match import find_scaffold_matches
from mmp_scaffold.scaffold import Scaffold


def _propane_scaffold():
    # C0(map1) - C1(core) - C2(map2); the two termini are graph-symmetric
    # when unsubstituted.
    mol = Chem.MolFromSmiles("CCC")
    mol.GetAtomWithIdx(0).SetAtomMapNum(1)
    mol.GetAtomWithIdx(2).SetAtomMapNum(2)
    return Scaffold.from_mol(mol, "propane")


def test_unsubstituted_molecule_gives_single_all_none_periphery():
    scaffold = _propane_scaffold()
    target = Chem.MolFromSmiles("CCC")

    results = find_scaffold_matches(target, scaffold)

    assert results == [{1: None, 2: None}]


def test_symmetric_unsubstituted_match_is_not_duplicated():
    # Both automorphisms of the unsubstituted scaffold produce the identical
    # periphery dict, so they must collapse to one result, not two.
    scaffold = _propane_scaffold()
    target = Chem.MolFromSmiles("CCC")

    results = find_scaffold_matches(target, scaffold)

    assert len(results) == 1
