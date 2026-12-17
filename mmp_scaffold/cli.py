"""Command-line entry point."""

from __future__ import annotations

import argparse
import csv
import sys
from pathlib import Path

from .io import load_molecules, load_scaffolds
from .pairs import assign_molecules, build_molecule_table, generate_pairs


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(
        description="Find scaffold-anchored matched molecular pairs."
    )
    parser.add_argument("--scaffolds", required=True, help="SD file of scaffolds")
    parser.add_argument("--molecules", required=True, help="SD file of molecules")
    parser.add_argument("--out", required=True, help="output CSV path (one row per pair)")
    parser.add_argument(
        "--molecules-out",
        dest="molecules_out",
        default=None,
        help=(
            "output CSV path (one row per molecule per matched pair it's "
            "in, with a matched_pair_id column). Defaults to --out with "
            "'_molecules' inserted before the extension."
        ),
    )
    parser.add_argument(
        "--property",
        dest="property_name",
        default=None,
        help="numeric SD property to report deltas for (e.g. IC50)",
    )
    parser.add_argument(
        "--id-prop",
        dest="id_prop",
        default=None,
        help="SD property to use as molecule ID (defaults to title line)",
    )
    args = parser.parse_args(argv)

    scaffolds = load_scaffolds(args.scaffolds)
    molecules = load_molecules(args.molecules, id_prop=args.id_prop)

    assignments = assign_molecules(molecules, scaffolds)
    pairs = generate_pairs(assignments, property_name=args.property_name)

    fieldnames = [
        "matched_pair_id",
        "scaffold_a",
        "scaffold_b",
        "mol_a",
        "mol_b",
        "smiles_a",
        "smiles_b",
        "attachment_points",
    ]
    if args.property_name:
        fieldnames += [
            f"{args.property_name}_a",
            f"{args.property_name}_b",
            f"{args.property_name}_ratio",
        ]

    with open(args.out, "w", newline="") as f:
        writer = csv.writer(f)
        writer.writerow(fieldnames)
        for p in pairs:
            row = [
                p.pair_id,
                p.scaffold_a,
                p.scaffold_b,
                p.mol_a,
                p.mol_b,
                p.smiles_a,
                p.smiles_b,
                ";".join(str(x) for x in p.attachment_points),
            ]
            if args.property_name:
                row += [p.property_a, p.property_b, p.property_ratio]
            writer.writerow(row)

    molecules_out = args.molecules_out
    if molecules_out is None:
        out_path = Path(args.out)
        molecules_out = str(out_path.with_name(out_path.stem + "_molecules" + out_path.suffix))

    molecule_rows = build_molecule_table(assignments, pairs, property_name=args.property_name)
    mol_fieldnames = ["mol_id", "smiles", "scaffold_ids"]
    if args.property_name:
        mol_fieldnames.append(args.property_name)
    mol_fieldnames.append("matched_pair_id")
    if args.property_name:
        mol_fieldnames.append(f"{args.property_name}_ratio")

    with open(molecules_out, "w", newline="") as f:
        writer = csv.writer(f)
        writer.writerow(mol_fieldnames)
        for r in molecule_rows:
            row = [r.mol_id, r.smiles, ";".join(r.scaffold_ids)]
            if args.property_name:
                row.append(r.property_value)
            row.append(r.matched_pair_id)
            if args.property_name:
                row.append(r.property_ratio)
            writer.writerow(row)

    print(
        f"{len(molecules)} molecules, {len(assignments)} scaffold assignments, "
        f"{len(pairs)} matched pairs -> {args.out}, {len(molecule_rows)} molecule rows -> {molecules_out}",
        file=sys.stderr,
    )
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
