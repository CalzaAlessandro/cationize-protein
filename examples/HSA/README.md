# HSA cationization example

This folder contains the **585-residue human serum albumin (HSA) series** at
five cumulative cationization levels (`0%`, `25%`, `50%`, `75%`, and `100%`),
generated directly with **`cationize-protein 1.0.0`** using the default protocol
(`openmm`, `coulomb`, `ff14SB`, `propka` at pH `7.4`, `--restraint-atoms backbone`,
planned ranking).

<picture>
  <source media="(prefers-color-scheme: dark)" srcset="../../docs/images/hsa_workflow_dark.gif">
  <img src="../../docs/images/hsa_workflow.gif" width="100%" alt="A colored cycle beside real HSA structures and potential surfaces, with fixed illustrations of the three local operations">
</picture>

## Files

```text
HSA/
├── 1n5u_native_ready.pdb
├── SITE_ORDER.csv
├── run.toml
├── 0/
├── 25/
│   ├── protein.pdb
│   ├── system.parm7
│   └── system.rst7
├── 50/
├── 75/
├── 100/
├── residue_templates/
├── series_summary.csv
├── modification_sites.csv
└── PROVENANCE.json
```

Each percentage has the same three structure files. `protein.pdb` is ready for
inspection or docking. Pair `system.parm7` with `system.rst7` from the **same
folder** to load the Amber topology and coordinates. These files describe dry,
minimized structures; they contain no production trajectories.

`SITE_ORDER.csv` records the full 99-step deterministic carboxylate selection
order (including the four buried-site fallback steps at steps 96–99).
`run.toml` stores a portable configuration matching the protocol.
`residue_templates/` contains the individual custom `.lib` files in Amber OFF
format. `modification_sites.csv` lists every modified residue and identifies
sites added since the preceding checkpoint. `PROVENANCE.json` records
protocol settings, verification flags, and SHA-256 checksums for all files.

## Series summary

| Cationization | Modified residues | Actual fraction of 99 groups | Protein charge, e | Disulfides |
|---|---:|---:|---:|---:|
| 0% | 0 | 0.00% | −14 | 17 |
| 25% | 25 | 25.25% | +36 | 17 |
| 50% | 50 | 50.51% | +86 | 17 |
| 75% | 74 | 74.75% | +134 | 17 |
| 100% | 99 | 100.00% | +183 | 17 |

Charges are rounded sums of topology partial charges (`ff14SB`, pH `7.4` PROPKA
protonation, with His67 shifting from `HIP` to `HIE` between steps 91 and 92).
Atom identity/order between `protein.pdb` and `system.parm7`, coordinate
agreement (`≤ 0.0005 Å` PDB rounding), cumulative modification sets, and all
17 `CYX` disulfides were verified at all five levels. Modified-residue charges
agree with the distributed OFF libraries within Amber topology printing
precision.

## Residue names

| Name | Original group | Context |
|---|---|---|
| ASC | Asp side-chain carboxyl | Internal residue |
| GLC | Glu side-chain carboxyl | Internal residue |
| ASX | Asp side-chain carboxyl | N-terminal residue |
| LET | C-terminal carboxyl | C-terminal Leu in this HSA model |

The native N-terminal amine is retained in `ASX`. `LET` modifies the terminal
carboxyl group; it does not modify the Leu side chain. The full package library
(`parameters/`) includes templates for all terminal residue identities.

## Reproduce or start a new calculation

With the environment activated and from the repository root:

```sh
# Reproduce the default 1.0.0 HSA series cleanly into a new folder:
cationize-protein run --pdb examples/HSA/1n5u_native_ready.pdb \
  --output hsa_new_series --formats amber

# Or launch from the portable configuration file (from examples/HSA/):
cationize-protein run --config run.toml
```

This creates a separate series using `cationize-protein 1.0.0` without
modifying the bundled example files or launching MD.

## Figure

All rendered structures are fitted on the same 585 Cα atoms and displayed with one
camera and scale. The camera is rolled to place the native IIB heart-tip axis
(residues 292–383) vertically. Protein cartoons are colored by secondary structure;
modified residues appear as heavy-atom sticks. Native backbone aliases are
used only in visualization copies so VMD can recognize the modified residues.
The downloadable example structures retain unmodified standard PDB/AMBER names.

The left panel contains the four text labels and highlights the active phase.
The right panel alternates cumulative HSA structures and their calculated
potential surfaces with fixed illustrations of amidation, minimization and
protonation. The same three operation examples are repeated in the cycles.
Their heading is **Cationization workflow**. Native HSA has no amidation page.
These pre-rendered illustrations document the four-step cationization cycle and
charge transition (render metadata and hashes of the archived visualization
inputs are stored in [HSA_PREVIEW.json](../../docs/images/HSA_PREVIEW.json)); the
structures and topologies in `examples/HSA/{0..100}/` are the `v1.0.0` outputs.

### Electrostatic ranking

<picture>
  <source media="(prefers-color-scheme: dark)" srcset="../../docs/images/cycle_step_potential_dark.png">
  <img src="../../docs/images/cycle_step_potential.png" width="650" alt="Native HSA surface colored by screened-Coulomb electrostatic potential, from minus 5 to plus 5 kBT per elementary charge">
</picture>

The surface is colored by a screened-Coulomb calculation using the native
topology charges, a solvent dielectric of 78.5, 0.15 M monovalent salt and
298 K. Blue indicates negative potential, silver gray zero and red positive potential. The
display uses the same 3 Å grid and fixed range of −5 to +5 kBT/e for all five
percentages. Native HSA is shown above; the animation includes all five surfaces.

### Amidation and rotation

<picture>
  <source media="(prefers-color-scheme: dark)" srcset="../../docs/images/cycle_step_amidation_dark.png">
  <img src="../../docs/images/cycle_step_amidation.png" width="650" alt="Fixed molecular illustration showing conversion of a carboxyl group into an aminoethylamide">
</picture>

The local example illustrates conversion of a carboxyl group into an
aminoethylamide. Rotations of the added group reduce steric overlap before
minimization. Hydrogen atoms are omitted. This illustration is reused for
all cationization levels.

### Energy minimization

<picture>
  <source media="(prefers-color-scheme: dark)" srcset="../../docs/images/cycle_step_minimization_dark.png">
  <img src="../../docs/images/cycle_step_minimization.png" width="650" alt="Fixed before-and-after example illustrating local energy minimization">
</picture>

The same before-and-after overlay illustrates local relaxation in every cycle.
Orange shows the starting geometry and green the relaxed geometry, fitted on
the local backbone. The illustrative coordinates come from a saved local
minimization; displacements retain their original scale.

### PROPKA protonation

<picture>
  <source media="(prefers-color-scheme: dark)" srcset="../../docs/images/cycle_step_protonation_dark.png">
  <img src="../../docs/images/cycle_step_protonation.png" width="650" alt="Schematic histidine titration curve: the protonated form predominates below pKa and the neutral form above pKa; introduced amines remain +1">
</picture>

PROPKA estimates pKa from the protein structure. The schematic histidine
curve shows the protonated fraction as pH increases relative to pKa. The
positive form (+1) predominates below pKa; the neutral form predominates
above it. The midpoint marks pKa. Each predicted pKa is compared with the
selected pH, here 7.4, to assign native ionization states. Introduced amines
remain fixed at +1. The curve illustrates this relation and contains no
site-specific pKa measurements.

Rendering, source hashes and calculation details are recorded in
[HSA_PREVIEW.json](../../docs/images/HSA_PREVIEW.json).
