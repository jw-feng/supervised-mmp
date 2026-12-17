"""Scaffold representation.

A scaffold is a molecule (parsed from the scaffolds SD file) whose atoms carry
MDL atom-atom-mapping numbers. Mapped atoms are exit vectors where periphery
substituents are allowed to attach in a real molecule; every other atom is
part of the fixed, discriminating core and must match with no additional
substitution.
"""

from __future__ import annotations

from dataclasses import dataclass, field

from rdkit import Chem


@dataclass
class Scaffold:
    scaffold_id: str
    mol: Chem.Mol
    # map number -> query atom index
    attachment_atoms: dict[int, int] = field(default_factory=dict)
    # query atom indices with no map number (fixed core, no extra substitution allowed)
    core_atom_indices: set[int] = field(default_factory=set)

    @property
    def attachment_points(self) -> frozenset[int]:
        return frozenset(self.attachment_atoms.keys())

    @classmethod
    def from_mol(cls, mol: Chem.Mol, scaffold_id: str) -> "Scaffold":
        attachment_atoms: dict[int, int] = {}
        core_atom_indices: set[int] = set()
        for atom in mol.GetAtoms():
            mapnum = atom.GetAtomMapNum()
            if mapnum:
                if mapnum in attachment_atoms:
                    raise ValueError(
                        f"scaffold {scaffold_id!r} has duplicate atom map number {mapnum}"
                    )
                attachment_atoms[mapnum] = atom.GetIdx()
            else:
                core_atom_indices.add(atom.GetIdx())
        if not attachment_atoms:
            raise ValueError(
                f"scaffold {scaffold_id!r} has no atom-mapped attachment points"
            )
        return cls(
            scaffold_id=scaffold_id,
            mol=mol,
            attachment_atoms=attachment_atoms,
            core_atom_indices=core_atom_indices,
        )
