from rdkit import Chem

from mmp_scaffold.pairs import ScaffoldAssignment, build_molecule_table, generate_pairs
from mmp_scaffold.scaffold import Scaffold


def _dummy_scaffold(scaffold_id: str) -> Scaffold:
    return Scaffold(
        scaffold_id=scaffold_id, mol=Chem.Mol(), attachment_atoms={1: 0}, core_atom_indices=set()
    )


def _assignment(
    scaffold_id: str, mol_id: str, periphery: dict, ic50: str | None = None
) -> ScaffoldAssignment:
    mol = Chem.MolFromSmiles("CCO")
    if ic50 is not None:
        mol.SetProp("IC50", ic50)
    return ScaffoldAssignment(
        scaffold=_dummy_scaffold(scaffold_id), mol=mol, mol_id=mol_id, periphery=periphery
    )


def test_molecule_with_one_pair_gets_a_single_row():
    assignments = [
        _assignment("s0", "m0", {1: None}, ic50="100"),
        _assignment("s1", "m1", {1: None}, ic50="40"),
    ]
    pairs = generate_pairs(assignments, property_name="IC50")

    rows = build_molecule_table(assignments, pairs, property_name="IC50")

    assert len(rows) == 2
    by_id = {r.mol_id: r for r in rows}
    # the two rows that are a matched pair share exactly one matched_pair_id
    assert by_id["m0"].matched_pair_id == by_id["m1"].matched_pair_id
    assert by_id["m0"].matched_pair_id != ""
    assert by_id["m0"].property_value == 100.0
    assert by_id["m1"].property_value == 40.0
    assert by_id["m0"].scaffold_ids == ("s0",)


def test_molecule_in_multiple_pairs_gets_one_row_per_pair():
    # m0 (s0) shares its periphery with both m1 and m2, which are both on
    # s1 -- m0 pairs with each of them, but m1 and m2 don't pair with each
    # other (same scaffold), so m0 should get two separate rows (one per
    # pair), each with a single matched_pair_id, not one row listing both.
    assignments = [
        _assignment("s0", "m0", {1: None}),
        _assignment("s1", "m1", {1: None}),
        _assignment("s1", "m2", {1: None}),
    ]
    pairs = generate_pairs(assignments)

    rows = build_molecule_table(assignments, pairs)

    m0_rows = [r for r in rows if r.mol_id == "m0"]
    m1_rows = [r for r in rows if r.mol_id == "m1"]
    m2_rows = [r for r in rows if r.mol_id == "m2"]

    assert len(m0_rows) == 2
    assert len(m1_rows) == 1
    assert len(m2_rows) == 1

    m0_pair_ids = {r.matched_pair_id for r in m0_rows}
    assert len(m0_pair_ids) == 2  # two distinct ids, not the same id twice
    assert m0_pair_ids == {m1_rows[0].matched_pair_id, m2_rows[0].matched_pair_id}


def test_molecule_with_no_partner_still_gets_a_row_with_blank_pair_id():
    # only one assignment -> no possible pair, but it still matched a
    # scaffold, so it belongs in the molecule table.
    assignments = [_assignment("s0", "m0", {1: None})]
    pairs = generate_pairs(assignments)

    rows = build_molecule_table(assignments, pairs)

    assert len(rows) == 1
    assert rows[0].mol_id == "m0"
    assert rows[0].matched_pair_id == ""


def test_molecule_table_preserves_assignment_order():
    assignments = [
        _assignment("s0", "m_z", {1: None}),
        _assignment("s1", "m_a", {1: None}),
    ]
    pairs = generate_pairs(assignments)

    rows = build_molecule_table(assignments, pairs)

    assert [r.mol_id for r in rows] == ["m_z", "m_a"]


def test_total_row_count_is_one_per_molecule_pair_participation():
    # m0 participates in 2 pairs, m1 and m2 in 1 each -> 4 rows total,
    # not 3 (one per distinct molecule).
    assignments = [
        _assignment("s0", "m0", {1: None}),
        _assignment("s1", "m1", {1: None}),
        _assignment("s1", "m2", {1: None}),
    ]
    pairs = generate_pairs(assignments)

    rows = build_molecule_table(assignments, pairs)

    assert len(rows) == 4
