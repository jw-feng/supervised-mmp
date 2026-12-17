from rdkit import Chem

from mmp_scaffold.pairs import ScaffoldAssignment, generate_pairs
from mmp_scaffold.scaffold import Scaffold


def _dummy_scaffold(scaffold_id: str) -> Scaffold:
    return Scaffold(
        scaffold_id=scaffold_id, mol=Chem.Mol(), attachment_atoms={1: 0}, core_atom_indices=set()
    )


def _assignment(scaffold_id: str, mol_id: str, periphery: dict) -> ScaffoldAssignment:
    return ScaffoldAssignment(
        scaffold=_dummy_scaffold(scaffold_id), mol=Chem.MolFromSmiles("C"), mol_id=mol_id,
        periphery=periphery,
    )


def test_three_scaffolds_sharing_periphery_give_all_pairwise_combinations():
    assignments = [
        _assignment("s0", "m0", {1: None}),
        _assignment("s1", "m1", {1: None}),
        _assignment("s2", "m2", {1: None}),
    ]

    pairs = generate_pairs(assignments)

    assert len(pairs) == 3
    pair_mol_sets = {frozenset((p.mol_a, p.mol_b)) for p in pairs}
    assert pair_mol_sets == {
        frozenset({"m0", "m1"}),
        frozenset({"m0", "m2"}),
        frozenset({"m1", "m2"}),
    }


def test_same_scaffold_assignments_never_pair_even_in_a_larger_group():
    assignments = [
        _assignment("s0", "m0", {1: None}),
        _assignment("s0", "m0b", {1: None}),  # same scaffold as m0
        _assignment("s1", "m1", {1: None}),
    ]

    pairs = generate_pairs(assignments)

    # only the two cross-scaffold combinations, never (m0, m0b)
    assert len(pairs) == 2
    for p in pairs:
        assert {p.mol_a, p.mol_b} != {"m0", "m0b"}


def test_different_attachment_point_sets_never_group_together():
    assignments = [
        _assignment("s0", "m0", {1: None}),
        _assignment("s1", "m1", {1: None, 2: None}),  # extra attachment point
    ]

    pairs = generate_pairs(assignments)

    assert pairs == []
