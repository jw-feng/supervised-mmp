from rdkit import Chem

from mmp_scaffold.match import find_scaffold_matches
from mmp_scaffold.scaffold import Scaffold


def _cno_scaffold():
    mol = Chem.MolFromSmiles("CNO")
    mol.GetAtomWithIdx(0).SetAtomMapNum(1)
    mol.GetAtomWithIdx(2).SetAtomMapNum(2)
    return Scaffold.from_mol(mol, "cno")


def test_two_independent_scaffold_occurrences_both_reported():
    # Two disconnected copies of the scaffold in one SD record (e.g. a salt,
    # or a co-crystal) -- these are genuinely two separate embeddings, not an
    # automorphism of the same atoms, and neither's periphery should leak
    # into the other's.
    scaffold = _cno_scaffold()
    part_a = Chem.MolFromSmiles("FCNOC")  # periphery: map1=F, map2=methyl
    part_b = Chem.MolFromSmiles("ClCNOCC")  # periphery: map1=Cl, map2=ethyl
    combined = Chem.CombineMols(part_a, part_b)

    results = find_scaffold_matches(combined, scaffold)

    assert len(results) == 2
    assert {1: "*F", 2: "*C"} in results
    assert {1: "*Cl", 2: "*CC"} in results


def test_disconnected_fragment_does_not_leak_into_periphery():
    # Regression guard: a molecule's periphery for one scaffold match must
    # never absorb an unrelated, disconnected part of the same Mol object.
    scaffold = _cno_scaffold()
    part_a = Chem.MolFromSmiles("FCNOC")
    unrelated = Chem.MolFromSmiles("c1ccccc1")
    combined = Chem.CombineMols(part_a, unrelated)

    results = find_scaffold_matches(combined, scaffold)

    assert results == [{1: "*F", 2: "*C"}]
