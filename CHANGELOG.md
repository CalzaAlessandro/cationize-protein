# Changelog

## Unreleased

### Behaviour changes

- **The carboxylate order is planned before minimization.** By default the whole
  order is ranked on the supplied structure (hydrogens added, protonation as
  supplied), so it is identical on every platform; the substitutions then follow
  that order with minimization after each step. `--relaxed-ranking` restores
  ranking on the minimized structure.
- **New site ranking.** Each carboxyl group is sampled on a lattice fixed to the
  group, with weights that change smoothly, and scored by its Boltzmann-weighted
  accessible volume. Rotating the protein no longer changes the order, exact ties
  are ordered by residue number and group instead of identifier text, and the single
  lowest grid point no longer decides. Site orders differ from earlier versions
  ([methods](docs/METHODS.md#progressive-site-ranking-and-steric-relaxation)).
- Python 3.11 to 3.14. Python 3.10 lacks `tomllib`; 3.15 has no stable OpenMM build.
- New hydrogens and missing atoms are placed with a fixed seed on the Reference
  platform. Earlier versions gave different coordinates on every run for inputs
  without hydrogens, so new results do not match older runs atom for atom.
- The 0% level is minimized with `--protonation fixed` too.
- Parameter exports are written only at requested percentages
  (`--export-every-step` restores the previous behaviour).
- The Python API default solver is `coulomb`, matching the command line.
- Run folders created by earlier versions cannot be resumed: the run record
  includes the source hashes.

### Added

- `--config`, `--init-config`, `--write-config`; `run.toml` in every run folder.
- `--platform auto`, `--threads`, `--sphere-radius`, `--grid-spacing`.
- `install.py --with-apbs`.
- `SITE_ORDER.csv` in every run folder and `--site-order` (or `selection.site_order` in
  the TOML file) to replay it on another machine or platform.
- `--relaxed-ranking` (TOML `selection.relaxed_ranking`), with a warning at start when the
  minimization setting does not repeat bit for bit.
- `ranking.json` records the rule, the volumes and `tied_at_top` for exact symmetry copies.

### Fixed

- `install.py --with-apbs` keeps a successful installation when no APBS build
  exists for the platform.
- Solver and engine time limits are reported as errors instead of a traceback.
- GROMACS export with ff19SB failed beyond single-residue CMAP cases.
- PBSA overflowed its parameter tables on proteins.
- OpenMM is capped below 8.7, whose beta breaks missing-atom repair in PDBFixer 1.12.
- Python 3.14: PROPKA 3.5.1 failed while reading its parameters.

- `fetch --pdb` keeps the structure when the mapped UniProt entry is inactive.
- The bundled library is found after `pip install --user` and similar layouts.
- The pinned APBS archive extracts (its repeated folder entries were rejected).
- PROPKA connectivity errors name the atom pairs instead of a deleted file.
- `setuptools>=77` is required by the license metadata.

### Slower

- Preparation and the initial structure take longer on large inputs, because
  hydrogens are now placed on the Reference platform (1,316 residues: `prepare`
  23 s instead of 15 s; 2,051 residues: 55 s instead of 32 s, Apple M3 Pro).

### Faster

- Intermediate substitutions are no longer exported.
- Six parameter assignments instead of eleven for the baseline and one step.
- Ten HSA substitutions on an Apple M3 Pro GPU: 131 s instead of 303 s.
- The screened-Coulomb sum runs about 3.8 times faster on HSA with identical results.
