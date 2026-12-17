from rdkit import Chem

from mmp_scaffold.pairs import ScaffoldAssignment, generate_pairs
from mmp_scaffold.scaffold import Scaffold


def _dummy_scaffold(scaffold_id: str) -> Scaffold:
    # generate_pairs only ever reads .scaffold_id, so an empty placeholder
    # mol is fine here -- no substructure matching happens in this file.
    return Scaffold(
        scaffold_id=scaffold_id, mol=Chem.Mol(), attachment_atoms={1: 0}, core_atom_indices=set()
    )


def _assignment(scaffold_id: str, mol_id: str, ic50: str | None) -> ScaffoldAssignment:
    mol = Chem.MolFromSmiles("C")
    if ic50 is not None:
        mol.SetProp("IC50", ic50)
    return ScaffoldAssignment(
        scaffold=_dummy_scaffold(scaffold_id), mol=mol, mol_id=mol_id, periphery={1: None}
    )


def test_delta_computed_when_both_numeric():
    assignments = [_assignment("s0", "m0", "100"), _assignment("s1", "m1", "40")]

    pairs = generate_pairs(assignments, property_name="IC50")

    assert len(pairs) == 1
    p = pairs[0]
    assert p.property_a == 100.0
    assert p.property_b == 40.0
    assert p.property_ratio == 2.5


def test_delta_is_none_when_property_missing_on_one_side():
    assignments = [_assignment("s0", "m0", None), _assignment("s1", "m1", "40")]

    pairs = generate_pairs(assignments, property_name="IC50")

    assert len(pairs) == 1  # structural pair still reported
    p = pairs[0]
    assert p.property_a is None
    assert p.property_b == 40.0
    assert p.property_ratio is None


def test_delta_is_none_when_property_non_numeric():
    assignments = [_assignment("s0", "m0", "n/a"), _assignment("s1", "m1", "40")]

    pairs = generate_pairs(assignments, property_name="IC50")

    assert len(pairs) == 1
    p = pairs[0]
    assert p.property_a is None
    assert p.property_ratio is None


def test_no_property_requested_leaves_fields_none():
    assignments = [_assignment("s0", "m0", "100"), _assignment("s1", "m1", "40")]

    pairs = generate_pairs(assignments, property_name=None)

    assert len(pairs) == 1
    p = pairs[0]
    assert p.property_a is None
    assert p.property_b is None
    assert p.property_ratio is None
