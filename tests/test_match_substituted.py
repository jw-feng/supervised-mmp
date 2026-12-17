from rdkit import Chem

from mmp_scaffold.match import find_scaffold_matches
from mmp_scaffold.scaffold import Scaffold


def _cno_scaffold():
    # C0(map1) - N1(core) - O2(map2); C and O are chemically distinct so
    # there is exactly one valid match orientation -- no automorphism to
    # worry about here, isolating the periphery-extraction logic itself.
    mol = Chem.MolFromSmiles("CNO")
    mol.GetAtomWithIdx(0).SetAtomMapNum(1)
    mol.GetAtomWithIdx(2).SetAtomMapNum(2)
    return Scaffold.from_mol(mol, "cno")


def test_single_substituent_at_each_attachment_point():
    scaffold = _cno_scaffold()
    target = Chem.MolFromSmiles("FCNOC")  # F on map1 side, methyl on map2 side

    results = find_scaffold_matches(target, scaffold)

    assert results == [{1: "*F", 2: "*C"}]


def test_only_one_side_substituted_leaves_other_as_none():
    scaffold = _cno_scaffold()
    target = Chem.MolFromSmiles("FCNO")  # only map1 side substituted

    results = find_scaffold_matches(target, scaffold)

    assert results == [{1: "*F", 2: None}]


def test_larger_substituent_is_canonicalized():
    scaffold = _cno_scaffold()
    target = Chem.MolFromSmiles("ClCNOCC(=O)O")  # map2 side carries -CH2-COOH

    results = find_scaffold_matches(target, scaffold)

    assert len(results) == 1
    periphery = results[0]
    assert periphery[1] == "*Cl"
    # Compare as a molecule, not a literal string, so canonical atom-order
    # choices in RDKit don't make this test brittle.
    got = Chem.MolFromSmiles(periphery[2].replace("*", "[*]"))
    expected = Chem.MolFromSmiles("[*]CC(=O)O")
    assert Chem.MolToSmiles(got) == Chem.MolToSmiles(expected)
