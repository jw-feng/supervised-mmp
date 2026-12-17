"""Build a small synthetic molecule SD file (with an IC50 property) to exercise
the scaffold-anchored MMP tool against data/scaffolds_atom_mapped.sdf.

Both scaffolds are a 6-membered aromatic ring carrying a carboxamide, differing
only at the ring position ortho to the amide (benzene, core "A", vs pyridine,
core "B"). Ring order used below (matches the scaffold's atom map numbering):

    ipso(amide) - swap_site(core A/B) - meta[map1] - para[map2]
    - meta'[map3] - ortho'[map4] - back to ipso
    amide N = map5

The library varies one axis at a time (map1 substituent, or the amide-N
substituent) across both cores, so every varied molecule has an exact
scaffold-swap partner -- plus a few negative controls.
"""

from __future__ import annotations

import math
import random

from rdkit import Chem
from rdkit.Chem import SDWriter

RANDOM_SEED = 42

# log-potency (pIC50) contribution of each substituent choice; purely
# synthetic, just needs to be deterministic and give clean pair deltas.
CORE_EFFECT = {"A": 0.0, "B": 0.3}  # A = benzene, B = pyridine
R1_EFFECT = {None: 0.0, "F": 0.2, "Cl": 0.4, "C": 0.1, "OC": -0.3, "Br": 0.5}
AMIDE_EFFECT = {None: 0.0, "C": 0.3, "CC": 0.1}

BASELINE_PIC50 = 6.0
NOISE_SD = 0.05


def ring_atom(sub: str | None) -> str:
    return "c" if sub is None else f"c({sub})"


def build_core_molecule(
    core: str,
    r1: str | None = None,
    r2: str | None = None,
    r3: str | None = None,
    r4: str | None = None,
    amide_sub: str | None = None,
    swap_sub: str | None = None,
) -> Chem.Mol:
    """core: "A" (benzene) or "B" (pyridine). swap_sub, if given, puts an
    (invalid, for a real scaffold match) extra substituent on the fixed
    swap-site atom -- used only to build the core-violation negative control.
    """
    swap_sym = "c" if core == "A" else "n"
    swap_atom = swap_sym if swap_sub is None else f"{swap_sym}({swap_sub})"
    amide_tail = amide_sub or ""
    smiles = (
        f"c1(C(=O)N{amide_tail})"
        f"{swap_atom}"
        f"{ring_atom(r1)}"
        f"{ring_atom(r2)}"
        f"{ring_atom(r3)}"
        f"{ring_atom(r4)}1"
    )
    mol = Chem.MolFromSmiles(smiles)
    if mol is None:
        raise ValueError(f"failed to build molecule from SMILES: {smiles}")
    return mol


def pic50_to_ic50_nm(pic50: float) -> float:
    return 10 ** (9 - pic50)


def make_record(
    mol_id: str,
    core: str,
    r1: str | None,
    amide_sub: str | None,
    rng: random.Random,
    r2: str | None = None,
    r3: str | None = None,
    r4: str | None = None,
) -> Chem.Mol:
    mol = build_core_molecule(core, r1=r1, r2=r2, r3=r3, r4=r4, amide_sub=amide_sub)
    pic50 = (
        BASELINE_PIC50
        + CORE_EFFECT[core]
        + R1_EFFECT.get(r1, 0.0)
        + AMIDE_EFFECT.get(amide_sub, 0.0)
        + rng.gauss(0, NOISE_SD)
    )
    ic50_nm = pic50_to_ic50_nm(pic50)
    mol.SetProp("_Name", mol_id)
    mol.SetProp("IC50", f"{ic50_nm:.2f}")
    mol.SetProp("core", core)
    mol.SetProp("R1", r1 or "H")
    mol.SetProp("amide_N_sub", amide_sub or "H")
    return mol


def main() -> None:
    rng = random.Random(RANDOM_SEED)
    molecules: list[Chem.Mol] = []

    # Set 1: vary R1 (map1) across both cores -> 5 matched pairs
    for r1 in [None, "F", "Cl", "C", "OC"]:
        tag = r1 or "H"
        molecules.append(make_record(f"cmpd_A_R1_{tag}", "A", r1, None, rng))
        molecules.append(make_record(f"cmpd_B_R1_{tag}", "B", r1, None, rng))

    # Set 2: vary the amide-N substituent (map5) across both cores -> 3 matched pairs
    for amide_sub in [None, "C", "CC"]:
        tag = amide_sub or "H"
        molecules.append(make_record(f"cmpd_A_N_{tag}", "A", None, amide_sub, rng))
        molecules.append(make_record(f"cmpd_B_N_{tag}", "B", None, amide_sub, rng))

    # Negative control 1: extra substituent on the fixed/discriminating swap
    # site -> must be excluded from scaffold assignment entirely (fixed-core
    # rule), so it should appear in zero pairs. Benzene's two ortho positions
    # (swap site and map4) are graph-symmetric when only one of them is
    # substituted, so a single ortho-Cl is ambiguous, not a violation.
    # Substituting *both* ortho positions guarantees that whichever one RDKit's
    # automorphism calls "swap" still ends up over-substituted.
    core_violation = build_core_molecule("A", swap_sub="Cl", r4="Cl")
    core_violation.SetProp("_Name", "cmpd_decoy_core_violation")
    core_violation.SetProp(
        "IC50", f"{pic50_to_ic50_nm(BASELINE_PIC50 + rng.gauss(0, NOISE_SD)):.2f}"
    )
    molecules.append(core_violation)

    # Negative control 2: unrelated chemotype (ibuprofen) -> no scaffold match at all.
    unrelated = Chem.MolFromSmiles("CC(C)Cc1ccc(cc1)C(C)C(=O)O")
    unrelated.SetProp("_Name", "cmpd_decoy_unrelated")
    unrelated.SetProp(
        "IC50", f"{pic50_to_ic50_nm(BASELINE_PIC50 + rng.gauss(0, NOISE_SD)):.2f}"
    )
    molecules.append(unrelated)

    # Negative control 3: singleton -- a substituent combination (R1=Br +
    # N-ethyl amide together) that only exists on core A, so it has no
    # scaffold-swap partner on core B.
    molecules.append(
        make_record("cmpd_singleton_A_Br_NEt", "A", "Br", "CC", rng)
    )

    out_path = "data/molecules_synthetic.sdf"
    writer = SDWriter(out_path)
    for mol in molecules:
        writer.write(mol)
    writer.close()
    print(f"wrote {len(molecules)} molecules to {out_path}")


if __name__ == "__main__":
    main()
