"""Match molecules against a scaffold and extract periphery fragments."""

from __future__ import annotations

from rdkit import Chem

from .scaffold import Scaffold


def _canonical_periphery(
    mol: Chem.Mol, match_set: set[int], atom_idx: int
) -> str | None:
    """Return the canonical SMILES of whatever hangs off ``atom_idx`` outside
    the scaffold match, or None if the position is unsubstituted.

    Only the fragment(s) directly reachable from the cut bond(s) count as
    periphery -- a molecule that happens to have another, unrelated
    disconnected component (a salt counter-ion, or a second independent
    scaffold occurrence elsewhere in the same SD record) must not leak into
    this attachment point's periphery just because it also lacks a match atom.
    """
    atom = mol.GetAtomWithIdx(atom_idx)
    cut_neighbor_idxs = {
        nbr.GetIdx() for nbr in atom.GetNeighbors() if nbr.GetIdx() not in match_set
    }
    if not cut_neighbor_idxs:
        return None
    cut_bonds = [
        mol.GetBondBetweenAtoms(atom_idx, nbr_idx).GetIdx() for nbr_idx in cut_neighbor_idxs
    ]

    # Kekulize first: if a cut bond is a ring bond (e.g. the attachment atom
    # is the ipso carbon of an aromatic substituent), fragmenting while it's
    # still flagged aromatic leaves the rest of that ring as an open chain
    # whose atoms are still marked aromatic -- RDKit can't sanitize that
    # ("non-ring atom marked aromatic"). Kekulizing first gives the cut bonds
    # explicit single/double orders instead, so the resulting fragments are
    # always sanitizable; SanitizeMol below re-aromatizes whatever still
    # forms a complete ring.
    kek_mol = Chem.Mol(mol)
    Chem.Kekulize(kek_mol, clearAromaticFlags=True)

    frag_mol = Chem.FragmentOnBonds(kek_mol, cut_bonds, addDummies=True)
    for a in frag_mol.GetAtoms():
        if a.GetAtomicNum() == 0:
            a.SetIsotope(0)
            a.SetAtomMapNum(0)

    frag_atom_map: list[tuple[int, ...]] = []
    frags = Chem.GetMolFrags(
        frag_mol, asMols=True, sanitizeFrags=True, fragsMolAtomMapping=frag_atom_map
    )

    periphery_smiles = []
    for frag, orig_atom_idxs in zip(frags, frag_atom_map):
        if cut_neighbor_idxs.isdisjoint(orig_atom_idxs):
            continue
        periphery_smiles.append(Chem.MolToSmiles(frag))
    if not periphery_smiles:
        return None
    return ".".join(sorted(periphery_smiles))


def find_scaffold_matches(
    mol: Chem.Mol, scaffold: Scaffold
) -> list[dict[int, str | None]]:
    """Find every valid scaffold match in ``mol`` and return one periphery
    dict (map number -> canonical substituent SMILES or None) per match.

    A match is only valid if every *unmapped* (core) scaffold atom has the
    same degree in the target molecule as in the scaffold query -- i.e. the
    discriminating core carries no extra substitution. Mapped attachment
    atoms may carry any periphery.
    """
    query = scaffold.mol
    # uniquify=False: a locally symmetric scaffold (e.g. an unsubstituted
    # benzene ring) has automorphisms that swap which physical atom plays
    # which mapped role. uniquify=True collapses those down to one arbitrary
    # choice, which can silently mislabel which attachment point a
    # substituent sits at. Keep every raw match and let the periphery-based
    # dedup below collapse only the ones that are truly identical.
    raw_matches = mol.GetSubstructMatches(query, uniquify=False, useChirality=False)

    results = []
    seen_peripheries = set()
    for match in raw_matches:
        match_set = set(match)

        valid = True
        for q_idx in scaffold.core_atom_indices:
            t_idx = match[q_idx]
            if mol.GetAtomWithIdx(t_idx).GetDegree() != query.GetAtomWithIdx(
                q_idx
            ).GetDegree():
                valid = False
                break
        if not valid:
            continue

        periphery: dict[int, str | None] = {}
        for mapnum, q_idx in scaffold.attachment_atoms.items():
            t_idx = match[q_idx]
            periphery[mapnum] = _canonical_periphery(mol, match_set, t_idx)

        key = tuple(sorted(periphery.items(), key=lambda kv: kv[0]))
        if key in seen_peripheries:
            continue
        seen_peripheries.add(key)
        results.append(periphery)

    return results
