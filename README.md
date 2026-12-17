# supervised-mmp

Scaffold-anchored matched molecular pair (MMP) detection.

Given a set of user-defined scaffolds and a library of molecules, this tool
finds **matched pairs**: two molecules that are identical except for which
scaffold they're built on. Concretely, `mol_A` contains `scaffold_A`,
`mol_B` contains `scaffold_B`, and everything attached to the scaffold (the
periphery / substituents) is identical between the two molecules.

This is the inverse of classic R-group matched-pair analysis: here the
**scaffold is the variable part** being swapped (e.g. a benzene-to-pyridine
core hop), and the substituents are held constant.

## Install

Needs `rdkit>=2026.3` and `pytest>=9.1` (see `requirements.txt`). Either a
venv or an existing conda env with those packages works.

venv:

```
python3 -m venv .venv
source .venv/bin/activate
pip install -r requirements.txt
```

conda (if you already have an env with rdkit, e.g. `rdkit2026033`):

```
conda activate rdkit2026033
pip install -r requirements.txt  # only needed to pick up pytest if missing
```

Then install the package itself (editable, so code changes take effect
without reinstalling). This puts an `mmp-scaffold` command on your `PATH`
whenever the env is active, so it can be run from any directory:

```
pip install -e .
```

## How scaffolds must be defined

Scaffolds are supplied as an SD file where each record's atoms carry MDL
atom-atom-mapping numbers (the same field RDKit reads into
`Atom.GetAtomMapNum()`):

- **Mapped atoms** (nonzero map number) are exit vectors — positions where a
  periphery substituent is allowed to attach. The same map number must mean
  "the same role" across every scaffold in the file, so a substituent found
  at map number `3` on one scaffold is compared against map number `3` on
  another.
- **Unmapped atoms** form the fixed, discriminating core. They must match
  exactly, with no extra substitution — this is what makes a scaffold swap a
  scaffold swap rather than just another R-group change.

See `data/scaffolds_atom_mapped.sdf` for a worked example: two 6-membered
aromatic-amide scaffolds, `Phenyl` and `Pyridine`, sharing five mapped
attachment points (1–5) and differing only at one unmapped ring atom (C vs. N).

A scaffold's ID in the output is its mol block's title line (RDKit's
`_Name`) if one is present, else a positional fallback (`scaffold_0`,
`scaffold_1`, ...).

Every scaffold needs at least one mapped atom.

### Drawing scaffolds in Ketcher

Any editor that writes MDL atom-map numbers will work. In Ketcher, draw each
scaffold, then give each exit-vector atom a map number. Ketcher shows a map
number as `.N.` next to the atom. Use the same number for the same position
on every scaffold, and leave the core atoms unmapped. Save the file as SDF.

![Defining the Phenyl and Pyridine scaffolds in Ketcher](Ketcher.png)

In this example, ring positions 1–4 and the amide nitrogen (5) are mapped
the same way on both scaffolds. The only unmapped difference is the ring
atom next to the amide, C on Phenyl and N on Pyridine.

## How molecules must be defined

Plain SD file, one record per molecule. No special annotation is required —
molecules are ordinary structures. Each molecule may carry arbitrary SD
tags (assay data, batch IDs, etc.); pass any numeric one via `--property` to
get pair-wise ratios in the output.

Molecule IDs come from (in order of preference): `--id-prop <tag>` if given,
else the SD title line, else a positional fallback (`mol_0`, `mol_1`, ...).

## Running the tool

```
mmp-scaffold \
  --scaffolds data/scaffolds_atom_mapped.sdf \
  --molecules data/molecules_synthetic.sdf \
  --property IC50 \
  --out data/output/pairs.csv
```

This writes `data/output/pairs.csv` and `data/output/pairs_molecules.csv`.
Example output from the synthetic data is checked in at those paths.

Options:

| Flag | Required | Description |
|---|---|---|
| `--scaffolds` | yes | SD file of atom-mapped scaffolds |
| `--molecules` | yes | SD file of molecules to mine for pairs |
| `--out` | yes | pairs CSV path (one row per matched pair) |
| `--molecules-out` | no | molecules CSV path (one row per molecule per matched pair it's in). Defaults to `--out` with `_molecules` inserted before the extension, e.g. `pairs.csv` -> `pairs_molecules.csv` |
| `--property` | no | numeric SD tag to report as `_a` / `_b` / `_ratio` (e.g. `IC50`) |
| `--id-prop` | no | SD tag to use as molecule ID (defaults to the title line) |

### Output

Two CSV files are written.

**Pairs file** (`--out`) — one row per matched pair:

```
matched_pair_id,scaffold_a,scaffold_b,mol_a,mol_b,smiles_a,smiles_b,attachment_points,IC50_a,IC50_b,IC50_ratio
MP_5,Phenyl,Pyridine,cmpd_A_R1_F,cmpd_B_R1_F,NC(=O)c1cccc(F)c1,NC(=O)c1cccc(F)n1,1;2;3;4;5,639.1,291.68,2.19
```

`matched_pair_id` uniquely identifies the row (`MP_1`, `MP_2`, ...) and is
what links it to the molecules file below. `smiles_a` / `smiles_b` are the
canonical SMILES of the two full molecules in the pair. `attachment_points`
lists the map numbers common to both scaffolds that were checked for
identity. `IC50_ratio = IC50_a / IC50_b`, rounded to 3 significant figures;
if `--property` is omitted, those three columns are left out entirely. If a
molecule is missing the property, it isn't numeric, or `IC50_b` is zero, the
pair is still reported with the `_ratio` field left blank.

`scaffold_a` is always the alphabetically-first `scaffold_id` of the pair
(everything else in the row -- `mol_a`, `smiles_a`, the property columns --
follows that same side), so a given scaffold pair is always reported in the
same direction regardless of which molecule appeared first in the input
file.

**Molecules file** (`--molecules-out`) — one row per molecule *per matched
pair it participates in*:

```
mol_id,smiles,scaffold_ids,IC50,matched_pair_id,IC50_ratio
cmpd_A_R1_H,NC(=O)c1ccccc1,Phenyl,1016.73,MP_1,1.99
cmpd_A_R1_H,NC(=O)c1ccccc1,Phenyl,1016.73,MP_2,2.32
cmpd_B_R1_H,NC(=O)c1ccccn1,Pyridine,511.26,MP_1,1.99
```

Two rows sharing a `matched_pair_id` are a matched pair — cross-reference it
against the pairs file's `matched_pair_id` column for the pair's scaffolds
and attachment points. `IC50_ratio` is that pair's ratio (same value, and
same `_a`/`_b` direction, as the pairs file's `IC50_ratio` column) — it's
not recomputed per molecule. A molecule that pairs with more than one
partner (as `cmpd_A_R1_H` does above, once with `cmpd_B_R1_H` via `MP_1` and
once with `cmpd_B_N_H` via `MP_2`) gets one row per pair, not one row
listing every id. A molecule that matched a scaffold but has no
scaffold-swap partner still gets a single row, with `matched_pair_id` and
`IC50_ratio` left blank.

A molecule that doesn't contain any scaffold, or contains one but with extra
substitution on a fixed core position, is excluded from both files — no
error.

### Visualizing matched pairs

The molecules file is laid out for plotting pairs. Plot `scaffold_ids` on
the x-axis and the property (e.g. `IC50`) on the y-axis. Then draw a line
between points that share a `matched_pair_id`. Each line is one scaffold
swap, and its slope shows how the swap changed the property.

![Matched pairs from pairs_molecules.csv, IC50 by scaffold](MMP_plot.png)

The screenshot was made in [DataWarrior](https://openmolecules.org/datawarrior/):
1. Open `pairs_molecules.csv`.
2. Make a 2D view with `scaffold_ids` on X and `IC50` on Y.
3. Treat IC50 logarithmically (Data → Treat Logarithmically).
4. In the view's **Set Connection Lines** dialog, set **Group & connect by**
   to `matched_pair_id` and **Connection order by** to `<X-axis>`.

In this synthetic set, every Phenyl → Pyridine swap lowers IC50.

## Generating synthetic test data

`scripts/generate_synthetic_molecules.py` builds
`data/molecules_synthetic.sdf`: a small library exercising both scaffolds
across several substituent series, with a synthetic `IC50` property (a
deterministic pIC50 formula plus small noise) and a few negative controls
(an unrelated chemotype, a fixed-core violation, and a singleton with no
scaffold-swap partner). Re-run it any time to regenerate that file:

```
python scripts/generate_synthetic_molecules.py
```

## Tests

```
pytest
```

`tests/` covers scaffold parsing, substructure matching and periphery
extraction (including scaffold symmetry and multi-fragment edge cases),
pairing logic, and the CLI end to end.

## Project layout

```
mmp_scaffold/
  scaffold.py   # Scaffold: splits atom-mapped attachment points from the fixed core
  match.py      # substructure matching + periphery (substituent) extraction
  pairs.py      # groups molecules by periphery, emits cross-scaffold pairs
  io.py         # SD file loading
  cli.py        # command-line entry point
scripts/
  generate_synthetic_molecules.py
data/
  scaffolds_atom_mapped.sdf
  molecules_synthetic.sdf
  output/
    pairs.csv            # example pairs output
    pairs_molecules.csv  # example molecules output
tests/
Ketcher.png              # scaffold-drawing example
MMP_plot.png             # matched-pair visualization example
```

## TODO: stereochemistry handling

How stereo is handled now:

- **R-groups (periphery):** stereo is kept. Each R-group is written as a
  stereo-aware canonical SMILES (`*[C@H](C)CC`, `*/C=C/C`), and pairs are
  grouped on an exact match of those strings. As a result, opposite
  enantiomers, E/Z isomers, and defined vs. undefined stereo at the same
  R-group are **never paired** with each other. Racemic and single-enantiomer
  compounds therefore don't pair.
- **Scaffold (core):** stereo is ignored. Substructure matching uses
  `useChirality=False`, so stereo drawn in the scaffold file has no effect,
  and molecules that differ only in core stereo all land in the same group.
  Stereo at the attachment atom itself is also lost, because that atom stays
  with the scaffold when the R-group is cut off.
- Enhanced stereo (AND/OR groups) is not considered anywhere. Stereo comes
  only from what `SDMolSupplier` reads (2D wedges or 3D geometry), with no
  standardization.

Options, possibly as CLI flags:

- [ ] **Compare stereo on the scaffold too:** match with `useChirality=True`
      and keep the attachment atom's stereo in the grouping key. This would
      make scaffolds that differ only in stereo (e.g. cis vs. trans) usable.
      Today every molecule matches both, producing nonsense pairs.
- [ ] **Treat stereoisomers as one compound:** write R-groups with
      `isomericSmiles=False`, or strip stereo before grouping, so that
      stereoisomers and undefined-stereo compounds pair with each other.
- [ ] **Standardize stereo before matching:** e.g. with `rdMolStandardize`,
      plus a decision on how to treat enhanced stereo groups, so that
      identical stereo drawn differently produces the same key.
