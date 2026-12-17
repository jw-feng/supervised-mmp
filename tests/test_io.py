from pathlib import Path

import pytest
from rdkit.Chem import SDWriter
from rdkit import Chem

from mmp_scaffold.io import load_molecules, load_scaffolds

DATA = Path(__file__).resolve().parent.parent / "data"


def test_load_scaffolds_uses_the_data_files_mol_block_names():
    scaffolds = load_scaffolds(str(DATA / "scaffolds_atom_mapped.sdf"))
    assert [s.scaffold_id for s in scaffolds] == ["Phenyl", "Pyridine"]


def test_load_scaffolds_falls_back_to_index_name_when_untitled(tmp_path):
    mol = Chem.MolFromSmiles("c1ccccc1")
    mol.GetAtomWithIdx(0).SetAtomMapNum(1)
    # deliberately no _Name set
    path = tmp_path / "untitled.sdf"
    writer = SDWriter(str(path))
    writer.write(mol)
    writer.close()

    scaffolds = load_scaffolds(str(path))

    assert [s.scaffold_id for s in scaffolds] == ["scaffold_0"]


def test_load_scaffolds_uses_mol_block_name_when_present(tmp_path):
    mol = Chem.MolFromSmiles("c1ccccc1")
    mol.GetAtomWithIdx(0).SetAtomMapNum(1)
    mol.SetProp("_Name", "benzene_core")
    path = tmp_path / "named.sdf"
    writer = SDWriter(str(path))
    writer.write(mol)
    writer.close()

    scaffolds = load_scaffolds(str(path))

    assert [s.scaffold_id for s in scaffolds] == ["benzene_core"]


def test_load_scaffolds_mixed_named_and_unnamed_records(tmp_path):
    named = Chem.MolFromSmiles("c1ccccc1")
    named.GetAtomWithIdx(0).SetAtomMapNum(1)
    named.SetProp("_Name", "benzene_core")

    unnamed = Chem.MolFromSmiles("c1ccncc1")
    unnamed.GetAtomWithIdx(0).SetAtomMapNum(1)
    # deliberately no _Name set

    path = tmp_path / "mixed.sdf"
    writer = SDWriter(str(path))
    writer.write(named)
    writer.write(unnamed)
    writer.close()

    scaffolds = load_scaffolds(str(path))

    assert [s.scaffold_id for s in scaffolds] == ["benzene_core", "scaffold_1"]


def test_load_molecules_uses_title_line_by_default():
    molecules = load_molecules(str(DATA / "molecules_synthetic.sdf"))
    ids = [m.GetProp("_mmp_id") for m in molecules]
    assert "cmpd_A_R1_H" in ids
    assert "cmpd_singleton_A_Br_NEt" in ids


def test_load_molecules_id_prop_overrides_title(tmp_path):
    mol = Chem.MolFromSmiles("CCO")
    mol.SetProp("_Name", "title_name")
    mol.SetProp("external_id", "EXT-001")
    path = tmp_path / "one.sdf"
    writer = SDWriter(str(path))
    writer.write(mol)
    writer.close()

    molecules = load_molecules(str(path), id_prop="external_id")
    assert molecules[0].GetProp("_mmp_id") == "EXT-001"


def test_load_molecules_falls_back_to_positional_id_when_untitled(tmp_path):
    mol = Chem.MolFromSmiles("CCO")
    path = tmp_path / "one.sdf"
    writer = SDWriter(str(path))
    writer.write(mol)
    writer.close()

    molecules = load_molecules(str(path))
    assert molecules[0].GetProp("_mmp_id") == "mol_0"


def test_load_scaffolds_missing_file_raises():
    with pytest.raises(OSError):
        load_scaffolds(str(DATA / "does_not_exist.sdf"))
