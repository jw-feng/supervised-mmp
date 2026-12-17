import pytest
from rdkit import Chem

from mmp_scaffold.scaffold import Scaffold


def test_from_mol_splits_mapped_and_core_atoms():
    mol = Chem.MolFromSmiles("CCO")
    mol.GetAtomWithIdx(0).SetAtomMapNum(1)

    scaffold = Scaffold.from_mol(mol, "s0")

    assert scaffold.attachment_atoms == {1: 0}
    assert scaffold.core_atom_indices == {1, 2}
    assert scaffold.attachment_points == frozenset({1})


def test_from_mol_rejects_duplicate_map_numbers():
    mol = Chem.MolFromSmiles("CCO")
    mol.GetAtomWithIdx(0).SetAtomMapNum(1)
    mol.GetAtomWithIdx(1).SetAtomMapNum(1)

    with pytest.raises(ValueError, match="duplicate atom map number"):
        Scaffold.from_mol(mol, "s0")


def test_from_mol_rejects_scaffold_with_no_attachment_points():
    mol = Chem.MolFromSmiles("CCO")

    with pytest.raises(ValueError, match="no atom-mapped attachment points"):
        Scaffold.from_mol(mol, "s0")
