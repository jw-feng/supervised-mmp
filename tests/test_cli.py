import csv
from pathlib import Path

from rdkit import Chem
from rdkit.Chem import SDWriter

from mmp_scaffold.cli import main

DATA = Path(__file__).resolve().parent.parent / "data"


def test_cli_end_to_end_on_synthetic_data(tmp_path):
    out_csv = tmp_path / "pairs.csv"

    ret = main(
        [
            "--scaffolds",
            str(DATA / "scaffolds_atom_mapped.sdf"),
            "--molecules",
            str(DATA / "molecules_synthetic.sdf"),
            "--property",
            "IC50",
            "--out",
            str(out_csv),
        ]
    )

    assert ret == 0
    assert out_csv.exists()

    with open(out_csv, newline="") as f:
        rows = list(csv.DictReader(f))

    assert len(rows) == 10
    assert {
        "matched_pair_id",
        "scaffold_a",
        "scaffold_b",
        "mol_a",
        "mol_b",
        "smiles_a",
        "smiles_b",
        "attachment_points",
        "IC50_a",
        "IC50_b",
        "IC50_ratio",
    } == set(rows[0].keys())

    # every pair gets a distinct, nonempty id
    pair_ids = [r["matched_pair_id"] for r in rows]
    assert all(pair_ids)
    assert len(set(pair_ids)) == len(pair_ids)

    by_mols = {(r["mol_a"], r["mol_b"]): r for r in rows}
    row = by_mols[("cmpd_A_R1_F", "cmpd_B_R1_F")]
    assert row["scaffold_a"] == "Phenyl"
    assert row["scaffold_b"] == "Pyridine"
    assert float(row["IC50_ratio"]) > 1
    assert row["smiles_a"]  # nonempty SMILES for each side of the pair
    assert row["smiles_b"]
    assert Chem.MolFromSmiles(row["smiles_a"]) is not None
    assert Chem.MolFromSmiles(row["smiles_b"]) is not None


def test_cli_without_property_omits_property_columns(tmp_path):
    out_csv = tmp_path / "pairs.csv"

    ret = main(
        [
            "--scaffolds",
            str(DATA / "scaffolds_atom_mapped.sdf"),
            "--molecules",
            str(DATA / "molecules_synthetic.sdf"),
            "--out",
            str(out_csv),
        ]
    )

    assert ret == 0
    with open(out_csv, newline="") as f:
        header = next(csv.reader(f))
    assert header == [
        "matched_pair_id",
        "scaffold_a",
        "scaffold_b",
        "mol_a",
        "mol_b",
        "smiles_a",
        "smiles_b",
        "attachment_points",
    ]


def test_cli_writes_molecules_csv_by_default_next_to_pairs_csv(tmp_path):
    out_csv = tmp_path / "pairs.csv"

    ret = main(
        [
            "--scaffolds",
            str(DATA / "scaffolds_atom_mapped.sdf"),
            "--molecules",
            str(DATA / "molecules_synthetic.sdf"),
            "--property",
            "IC50",
            "--out",
            str(out_csv),
        ]
    )
    assert ret == 0

    molecules_csv = tmp_path / "pairs_molecules.csv"
    assert molecules_csv.exists()

    with open(out_csv, newline="") as f:
        pair_rows = list(csv.DictReader(f))
    with open(molecules_csv, newline="") as f:
        mol_rows = list(csv.DictReader(f))

    assert mol_rows[0].keys() == {
        "mol_id",
        "smiles",
        "scaffold_ids",
        "IC50",
        "matched_pair_id",
        "IC50_ratio",
    }
    # every molecule that appeared in the pairs file gets at least one row,
    # plus the singleton that matched a scaffold but had no partner (it
    # still gets a row, with a blank matched_pair_id).
    mol_ids_in_pairs = {r["mol_a"] for r in pair_rows} | {r["mol_b"] for r in pair_rows}
    assert {r["mol_id"] for r in mol_rows} == mol_ids_in_pairs | {"cmpd_singleton_A_Br_NEt"}

    def rows_for(mol_id: str) -> list[dict]:
        return [r for r in mol_rows if r["mol_id"] == mol_id]

    singleton_rows = rows_for("cmpd_singleton_A_Br_NEt")
    assert len(singleton_rows) == 1
    assert singleton_rows[0]["matched_pair_id"] == ""

    # cmpd_A_R1_F appears in exactly one pair -> exactly one row, whose id
    # matches the pairs file's id for that (mol_a, mol_b) combination
    pair_row = next(
        r for r in pair_rows if (r["mol_a"], r["mol_b"]) == ("cmpd_A_R1_F", "cmpd_B_R1_F")
    )
    assert [r["matched_pair_id"] for r in rows_for("cmpd_A_R1_F")] == [
        pair_row["matched_pair_id"]
    ]
    assert [r["matched_pair_id"] for r in rows_for("cmpd_B_R1_F")] == [
        pair_row["matched_pair_id"]
    ]
    # the molecule row's ratio matches the pair row's ratio for both sides
    assert rows_for("cmpd_A_R1_F")[0]["IC50_ratio"] == pair_row["IC50_ratio"]
    assert rows_for("cmpd_B_R1_F")[0]["IC50_ratio"] == pair_row["IC50_ratio"]

    # cmpd_A_R1_H is the shared unsubstituted baseline -- it pairs with two
    # different partners, so it must get two separate rows, each with its
    # own single matched_pair_id, not one row listing both.
    baseline_rows = rows_for("cmpd_A_R1_H")
    assert len(baseline_rows) == 2
    baseline_ids = {r["matched_pair_id"] for r in baseline_rows}
    assert len(baseline_ids) == 2
    assert all(pid for pid in baseline_ids)


def test_cli_molecules_out_overrides_default_path(tmp_path):
    out_csv = tmp_path / "pairs.csv"
    custom_molecules_csv = tmp_path / "custom_molecules.csv"

    ret = main(
        [
            "--scaffolds",
            str(DATA / "scaffolds_atom_mapped.sdf"),
            "--molecules",
            str(DATA / "molecules_synthetic.sdf"),
            "--out",
            str(out_csv),
            "--molecules-out",
            str(custom_molecules_csv),
        ]
    )

    assert ret == 0
    assert custom_molecules_csv.exists()
    assert not (tmp_path / "pairs_molecules.csv").exists()


def test_cli_respects_id_prop(tmp_path):
    scaffolds_src = DATA / "scaffolds_atom_mapped.sdf"

    mol_a = Chem.MolFromSmiles("c1ccc(cc1)C(=O)N")  # matches Phenyl (benzamide)
    mol_a.SetProp("_Name", "ignored_title_a")
    mol_a.SetProp("batch_id", "BATCH-A")
    mol_b = Chem.MolFromSmiles("c1ccc(nc1)C(=O)N")  # matches Pyridine (nicotinamide-like)
    mol_b.SetProp("_Name", "ignored_title_b")
    mol_b.SetProp("batch_id", "BATCH-B")

    molecules_path = tmp_path / "molecules.sdf"
    writer = SDWriter(str(molecules_path))
    writer.write(mol_a)
    writer.write(mol_b)
    writer.close()

    out_csv = tmp_path / "pairs.csv"
    ret = main(
        [
            "--scaffolds",
            str(scaffolds_src),
            "--molecules",
            str(molecules_path),
            "--id-prop",
            "batch_id",
            "--out",
            str(out_csv),
        ]
    )

    assert ret == 0
    with open(out_csv, newline="") as f:
        rows = list(csv.DictReader(f))
    assert len(rows) == 1
    assert {rows[0]["mol_a"], rows[0]["mol_b"]} == {"BATCH-A", "BATCH-B"}
