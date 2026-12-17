from pathlib import Path

from mmp_scaffold.io import load_molecules, load_scaffolds
from mmp_scaffold.pairs import assign_molecules, generate_pairs

DATA = Path(__file__).resolve().parent.parent / "data"


def _load():
    scaffolds = load_scaffolds(str(DATA / "scaffolds_atom_mapped.sdf"))
    molecules = load_molecules(str(DATA / "molecules_synthetic.sdf"))
    return scaffolds, molecules


def test_decoys_get_no_scaffold_assignment():
    scaffolds, molecules = _load()
    assignments = assign_molecules(molecules, scaffolds)
    assigned_ids = {a.mol_id for a in assignments}
    assert "cmpd_decoy_core_violation" not in assigned_ids
    assert "cmpd_decoy_unrelated" not in assigned_ids


def test_symmetric_benzene_scaffold_gets_both_labelings():
    # cmpd_A_R1_F is benzene-cored and substituted at only one of the two
    # graph-equivalent meta positions; without considering both raw
    # automorphisms this silently fails to line up with the pyridine partner.
    scaffolds, molecules = _load()
    assignments = assign_molecules(molecules, scaffolds)
    peripheries = [a.periphery for a in assignments if a.mol_id == "cmpd_A_R1_F"]
    assert {1: None, 2: None, 3: "*F", 4: None, 5: None} in peripheries
    assert {1: "*F", 2: None, 3: None, 4: None, 5: None} in peripheries


def test_singleton_produces_no_pair():
    scaffolds, molecules = _load()
    assignments = assign_molecules(molecules, scaffolds)
    pairs = generate_pairs(assignments, property_name="IC50")
    involved = {p.mol_a for p in pairs} | {p.mol_b for p in pairs}
    assert "cmpd_singleton_A_Br_NEt" not in involved


def test_expected_pair_count_and_direction():
    scaffolds, molecules = _load()
    assignments = assign_molecules(molecules, scaffolds)
    pairs = generate_pairs(assignments, property_name="IC50")

    # 4 R1-substituent pairs (H, F, Cl, C, OC minus H counted separately
    # below) + 2 amide-N pairs (C, CC) + 4 pairs from the H/H baseline
    # compound being shared by both series (2 scaffold-A x 2 scaffold-B).
    assert len(pairs) == 10

    by_mols = {(p.mol_a, p.mol_b): p for p in pairs}
    p = by_mols[("cmpd_A_R1_F", "cmpd_B_R1_F")]
    assert p.scaffold_a == "Phenyl"
    assert p.scaffold_b == "Pyridine"
    # pyridine core (B) was parameterized to be more potent (lower IC50)
    assert p.property_ratio > 1
