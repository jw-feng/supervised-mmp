"""Assign molecules to scaffolds and generate matched pairs across scaffolds."""

from __future__ import annotations

from collections import defaultdict
from dataclasses import dataclass
from itertools import combinations

from rdkit import Chem

from .match import find_scaffold_matches
from .scaffold import Scaffold


@dataclass
class ScaffoldAssignment:
    scaffold: Scaffold
    mol: Chem.Mol
    mol_id: str
    periphery: dict[int, str | None]


@dataclass
class MatchedPair:
    scaffold_a: str
    scaffold_b: str
    mol_a: str
    mol_b: str
    smiles_a: str
    smiles_b: str
    attachment_points: tuple[int, ...]
    property_a: float | None = None
    property_b: float | None = None
    property_ratio: float | None = None
    pair_id: str = ""


@dataclass
class MoleculeRow:
    mol_id: str
    smiles: str
    scaffold_ids: tuple[str, ...]
    property_value: float | None
    matched_pair_id: str
    property_ratio: float | None = None


def assign_molecules(
    molecules: list[Chem.Mol], scaffolds: list[Scaffold]
) -> list[ScaffoldAssignment]:
    assignments = []
    for mol in molecules:
        mol_id = mol.GetProp("_mmp_id")
        for scaffold in scaffolds:
            for periphery in find_scaffold_matches(mol, scaffold):
                assignments.append(ScaffoldAssignment(scaffold, mol, mol_id, periphery))
    return assignments


def _get_float_prop(mol: Chem.Mol, name: str) -> float | None:
    if not mol.HasProp(name):
        return None
    try:
        return float(mol.GetProp(name))
    except ValueError:
        return None


def generate_pairs(
    assignments: list[ScaffoldAssignment],
    property_name: str | None = None,
) -> list[MatchedPair]:
    groups: dict[tuple, list[ScaffoldAssignment]] = defaultdict(list)
    for a in assignments:
        key = tuple(sorted(a.periphery.items(), key=lambda kv: kv[0]))
        groups[key].append(a)

    pairs: list[MatchedPair] = []
    for group in groups.values():
        for x, y in combinations(group, 2):
            if x.scaffold.scaffold_id == y.scaffold.scaffold_id:
                continue
            if x.mol_id == y.mol_id:
                continue

            # Order "a"/"b" by scaffold_id, not by input order, so a given
            # scaffold pair is always reported in the same direction.
            a1, a2 = (x, y) if x.scaffold.scaffold_id < y.scaffold.scaffold_id else (y, x)

            prop_a = prop_b = ratio = None
            if property_name:
                prop_a = _get_float_prop(a1.mol, property_name)
                prop_b = _get_float_prop(a2.mol, property_name)
                if prop_a is not None and prop_b is not None and prop_b != 0:
                    ratio = float(f"{prop_a / prop_b:.3g}")

            pairs.append(
                MatchedPair(
                    scaffold_a=a1.scaffold.scaffold_id,
                    scaffold_b=a2.scaffold.scaffold_id,
                    mol_a=a1.mol_id,
                    mol_b=a2.mol_id,
                    smiles_a=Chem.MolToSmiles(a1.mol),
                    smiles_b=Chem.MolToSmiles(a2.mol),
                    attachment_points=tuple(sorted(a1.periphery.keys())),
                    property_a=prop_a,
                    property_b=prop_b,
                    property_ratio=ratio,
                )
            )

    for i, p in enumerate(pairs, start=1):
        p.pair_id = f"MP_{i}"
    return pairs


def build_molecule_table(
    assignments: list[ScaffoldAssignment],
    pairs: list[MatchedPair],
    property_name: str | None = None,
) -> list[MoleculeRow]:
    """One row per (molecule, matched pair) it participates in: a molecule
    that is part of N matched pairs gets N rows, each with a single
    matched_pair_id, rather than one row with every id concatenated. A
    molecule that matched a scaffold but has no pair partner still gets a
    single row, with matched_pair_id left blank."""
    order: list[str] = []
    seen_mols: set[str] = set()
    for a in assignments:
        if a.mol_id not in seen_mols:
            seen_mols.add(a.mol_id)
            order.append(a.mol_id)

    rows_by_mol: dict[str, list[MoleculeRow]] = defaultdict(list)
    for p in pairs:
        rows_by_mol[p.mol_a].append(
            MoleculeRow(
                mol_id=p.mol_a,
                smiles=p.smiles_a,
                scaffold_ids=(p.scaffold_a,),
                property_value=p.property_a,
                matched_pair_id=p.pair_id,
                property_ratio=p.property_ratio,
            )
        )
        rows_by_mol[p.mol_b].append(
            MoleculeRow(
                mol_id=p.mol_b,
                smiles=p.smiles_b,
                scaffold_ids=(p.scaffold_b,),
                property_value=p.property_b,
                matched_pair_id=p.pair_id,
                property_ratio=p.property_ratio,
            )
        )

    smiles_by_mol: dict[str, str] = {}
    scaffold_ids_by_mol: dict[str, list[str]] = {}
    for a in assignments:
        smiles_by_mol.setdefault(a.mol_id, Chem.MolToSmiles(a.mol))
        scaffold_ids = scaffold_ids_by_mol.setdefault(a.mol_id, [])
        if a.scaffold.scaffold_id not in scaffold_ids:
            scaffold_ids.append(a.scaffold.scaffold_id)

    property_by_mol: dict[str, float | None] = {}
    if property_name:
        for a in assignments:
            property_by_mol.setdefault(a.mol_id, _get_float_prop(a.mol, property_name))

    rows: list[MoleculeRow] = []
    for mol_id in order:
        if mol_id in rows_by_mol:
            rows.extend(rows_by_mol[mol_id])
        else:
            rows.append(
                MoleculeRow(
                    mol_id=mol_id,
                    smiles=smiles_by_mol[mol_id],
                    scaffold_ids=tuple(scaffold_ids_by_mol[mol_id]),
                    property_value=property_by_mol.get(mol_id) if property_name else None,
                    matched_pair_id="",
                )
            )
    return rows
