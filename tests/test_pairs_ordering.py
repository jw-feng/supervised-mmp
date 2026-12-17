from rdkit import Chem

from mmp_scaffold.pairs import ScaffoldAssignment, generate_pairs
from mmp_scaffold.scaffold import Scaffold


def _dummy_scaffold(scaffold_id: str) -> Scaffold:
    return Scaffold(
        scaffold_id=scaffold_id, mol=Chem.Mol(), attachment_atoms={1: 0}, core_atom_indices=set()
    )


def _assignment(scaffold_id: str, mol_id: str, ic50: str | None = None) -> ScaffoldAssignment:
    mol = Chem.MolFromSmiles("C")
    if ic50 is not None:
        mol.SetProp("IC50", ic50)
    return ScaffoldAssignment(
        scaffold=_dummy_scaffold(scaffold_id), mol=mol, mol_id=mol_id, periphery={1: None}
    )


def test_scaffold_a_is_always_the_alphabetically_first_scaffold_id():
    # "z" is inserted before "a" here -- input order must not matter.
    assignments = [_assignment("z_scaffold", "m_z"), _assignment("a_scaffold", "m_a")]

    pairs = generate_pairs(assignments)

    assert len(pairs) == 1
    p = pairs[0]
    assert p.scaffold_a == "a_scaffold"
    assert p.scaffold_b == "z_scaffold"
    assert p.mol_a == "m_a"
    assert p.mol_b == "m_z"


def test_property_and_smiles_columns_follow_the_reordered_scaffold():
    assignments = [
        _assignment("z_scaffold", "m_z", ic50="40"),
        _assignment("a_scaffold", "m_a", ic50="100"),
    ]

    pairs = generate_pairs(assignments, property_name="IC50")

    assert len(pairs) == 1
    p = pairs[0]
    # property_a/property_b must track scaffold_a/scaffold_b, not input order
    assert p.property_a == 100.0
    assert p.property_b == 40.0
    assert p.property_ratio == 2.5


def test_ordering_is_consistent_regardless_of_which_input_order_is_given():
    forward = generate_pairs([_assignment("a_scaffold", "m_a"), _assignment("z_scaffold", "m_z")])
    backward = generate_pairs([_assignment("z_scaffold", "m_z"), _assignment("a_scaffold", "m_a")])

    assert (forward[0].scaffold_a, forward[0].scaffold_b) == (
        backward[0].scaffold_a,
        backward[0].scaffold_b,
    )
