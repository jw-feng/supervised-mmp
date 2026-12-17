"""SD file loading helpers."""

from __future__ import annotations

from rdkit import Chem

from .scaffold import Scaffold


def load_scaffolds(path: str) -> list[Scaffold]:
    supplier = Chem.SDMolSupplier(path, removeHs=False)
    scaffolds = []
    for idx, mol in enumerate(supplier):
        if mol is None:
            raise ValueError(f"{path}: record {idx} failed to parse")
        name = mol.GetProp("_Name") if mol.HasProp("_Name") and mol.GetProp("_Name") else f"scaffold_{idx}"
        scaffolds.append(Scaffold.from_mol(mol, name))
    if not scaffolds:
        raise ValueError(f"{path}: no scaffolds found")
    return scaffolds


def load_molecules(path: str, id_prop: str | None = None) -> list[Chem.Mol]:
    supplier = Chem.SDMolSupplier(path, removeHs=False)
    molecules = []
    for idx, mol in enumerate(supplier):
        if mol is None:
            raise ValueError(f"{path}: record {idx} failed to parse")
        if id_prop and mol.HasProp(id_prop):
            mol_id = mol.GetProp(id_prop)
        elif mol.HasProp("_Name") and mol.GetProp("_Name"):
            mol_id = mol.GetProp("_Name")
        else:
            mol_id = f"mol_{idx}"
        mol.SetProp("_mmp_id", mol_id)
        molecules.append(mol)
    return molecules
