# Changelog

## 1.2.0 - 2026-12-13

### Improved parameters

- **Refitted all 5 neutral (`q = 0`) zwitterionic templates (`AST`, `GLT`, `ASZ`, `GLZ`, `CMT`)**
  using PCM-optimized geometries followed by Amber-standard gas-phase `HF/6-31G(d) Pop=MK` ESP
  fitting (`--Link1--`), eliminating gas-phase salt-bridge overpolarization and reducing ESP RRMS
  by 13–45% across all 10 conformers (`0.055–0.100`).
- **Dedicated custom alkyl-amide carbon type `JC` (`parameters/cationize_torsions.frcmod`).**
  Verified unused across all 429 Amber 25 atom types and OpenMM XML force fields. Clones Amber `CT`
  mass, LJ, bond, angle, and non-overridden torsion parameters while replacing only the spurious
  legacy proline/backbone `CT–CT–N–C` barrier on `C–N–JC–CT` (`tau1`) with a relaxed-scan fit to
  `wB97XD/6-311++G(d,p)` SMD water (`V1 = 0.256 [0°]`, `V2 = 0.759 [0°]`, `V3 = 0.353 [0°]`
  kcal/mol; relaxed GBn2 barrier `9.60 → 5.41` vs QM `5.26 kcal/mol`, RMSE `1.481 → 0.215 kcal/mol`).
  Native `PRO`/`HYP` and `ff99SBildn` backbone `CT–CT–N–C` parameters remain completely untouched.
- Dynamic `.frcmod` loader in `forcefields.py` and `openmm_backend.py` keeps Amber (`tleap` /
  `parm7`), OpenMM (`ff14SB`, `ff19SB`, `ff99SBildn`), and GROMACS exports consistent from one
  source of truth.

### Fixed

- `qm.py`: accept Gaussian 16's `Optimization completed on the basis of negligible forces.` message.

## 1.1.0 - 2026-12-13

### Added

- **Custom experimental site order files (`--site-order` / `selection.site_order`).**
  In addition to replaying a saved `SITE_ORDER.csv`, `--site-order` now accepts
  human-readable plain-text lists (e.g. `A:56`, `A:GLU60`, `A:585:terminal`, with
  `#` comments) and custom CSV files (`chain,residue[,residue_name][,group][,step]`).
  All entries are resolved and validated against the input structure before
  minimization starts; shorter lists apply the supplied sites first and hand
  remaining steps to the built-in ranking rule.

### Fixed

- **`CMT` (`ff19SB` / `ff14SB`) force-field fallback** in `parameter_assignment.py`
  and **`--restraint-atoms heavy` anchoring** of native unmodified side chains.
- Removed unused legacy code paths and aligned module architecture with companion
  [`anionize-protein`](https://github.com/CalzaAlessandro/anionize-protein).

### Documentation and visuals

- Replaced light and dark repository banners with clean, symmetric, overlap-free
  surface-charge progression illustrations (`docs/images/banner.webp`,
  `docs/images/banner_dark.webp`).

## 1.0.1 - 2026-12-12

### Fixed

- **`ff19SB`: carbonyl oxygen of C-terminal cationized residues.** The amidated
  C-terminus took the carboxylate `O2` type of the native C-terminal template, which
  has no `O2-C-N` angle term, so one angle of the residue was left unrestrained
  (22 of the 23 C-terminal templates available in `ff19SB`). It now uses the carbonyl `O` type.
  `ff14SB` and `ff99SBildn` were not affected.

### Added

- Parameter assignment fails with an error when a bond or angle of the structure has no
  force-field term, which OpenMM otherwise ignores silently.

## 1.0.0 - 2026-12-07

### Added

- `--restraint-atoms heavy` mode to anchor every unmodified native crystal heavy
  atom for docking and structure-based design pipelines (`0.04 Å` heavy-atom
  RMSD on `1N5U` HSA vs `0.32 Å` with `--restraint-atoms backbone`).
- Optional `[cuda]` extra (`pip install "cationize-protein[cuda] @ ..."`) for
  Linux NVIDIA GPUs (`openmm[cuda12]>=8.6,<8.7`), plus ready-to-use
  `environment.yml` and `environment-full.yml` Conda/Mamba specifications.
- Crystal PDB chain ID, residue numbering, and insertion-code preservation across
  `protein.pdb` and `exports/protein.pdb` (validated on 4-chain IgG2a `1IGT`
  with 16 insertion codes).
- Disordered-crystal recovery without coordinate drift: automatic PROPKA
  temporary-relaxation fallback in `prepare` (tested on `1A3N`, `0.0 Å` heavy
  drift) and deterministic H-only local relaxation in `run` (`mass = 0` on heavy
  atoms, tested on 63,390-atom `1DP0`).
- `--config`, `--init-config`, `--write-config`; `run.toml` in every run folder.
- `--platform auto`, `--threads`, `--sphere-radius`, `--grid-spacing` /
  `--sampling-spacing`.
- `SITE_ORDER.csv` in every run folder and `--site-order` (or
  `selection.site_order` in TOML) to replay trajectories across machines.
- `--relaxed-ranking` (TOML `selection.relaxed_ranking`), with a startup warning
  when minimization settings are non-deterministic.
- `ranking.json` records the rule, volumes, and `tied_at_top` symmetry indicators.
- `examples/HSA` refreshed with a full `0/25/50/75/100%` HSA series generated
  by `cationize-protein 1.0.0`.

### Behaviour changes

- **Non-interactive CLI defaults.** `run` uses `openmm`, `coulomb`, `ff14SB`,
  `propka`, `--restraint-atoms backbone`, `--platform auto`, and
  `--threads auto` without stdin prompts.
- **The carboxylate order is planned before minimization.** By default the whole
  order is ranked on the supplied structure (hydrogens added, protonation as
  supplied), so it is identical on every platform; `--relaxed-ranking` restores
  ranking on the minimized structure.
- **New site ranking.** Each carboxyl group is sampled on a lattice fixed to the
  group, with smooth weights and Boltzmann-weighted accessible volume scoring
  ([methods](docs/METHODS.md#progressive-site-ranking-and-steric-relaxation)).
  **Site orders differ from 0.1.0.**
- **Run folders created by earlier versions cannot be resumed**: the run record
  includes the source hashes.
- Python 3.11 to 3.14 supported (`requires-python = ">=3.11,<3.15"`).
- New hydrogens and missing atoms are placed with a fixed seed on one CPU thread
  (`Reference` as fallback). 0.1.0 gave different coordinates on every run for
  inputs without hydrogens, so results do not match 0.1.0 runs atom for atom.
- The `0%` level is minimized with `--protonation fixed` too.
- Parameter exports are written at requested `--percentages` stages
  (`--export-every-step` exports every intermediate step).

### Fixed

- **OpenMM `GBn2` convergence failure** on disulfide/methionine structures
  (reproduced on RNase A `1KF5` across `CPU`, `CUDA`, and `OpenCL`): scaled
  public vector-norm force tolerance (`kcal/(mol Å)`) by `1/√3` for OpenMM
  component-RMS convergence and bridged `GBn2` sulfur screening discontinuities
  (`S_S < 0`) with deterministic steepest-descent steps before L-BFGS restarts.
- `install.py --with-apbs` keeps a successful installation when no APBS build
  exists for the platform.
- Solver and engine time limits are reported cleanly without Python tracebacks.
- GROMACS export with `ff19SB` preserves residue-specific CMAP grids.
- PBSA exports deduplicate dihedral tables cleanly across large proteins.
- OpenMM is pinned to `<8.7` for PDBFixer 1.12 compatibility, and PROPKA 3.5.1
  parameter loading works cleanly under Python 3.14.
- `fetch --pdb` retains structures mapped to inactive UniProt entries, `parameters/`
  discovery works cleanly after `pip install --user` and non-editable wheel
  installs, and `setuptools>=77` metadata compliance is enforced.

### Faster and smaller

- Multi-stage optimization cuts on-disk footprint by `3.0–3.5×` (combining duplicate
  `parm7` dihedral types, deduplicated PROPKA mappings, compact JSON, and hardlinked
  checkpoints) and speeds up `1N5U` HSA 10-step planned runs to `98.0 s` on Apple
  M3 Pro (`OpenCL`) and `119.2 s` on NVIDIA L40S (`CUDA`).
