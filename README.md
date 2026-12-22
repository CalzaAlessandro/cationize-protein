> [!IMPORTANT]
> **This repository is archived and has been superseded by [`supercharge-protein`](https://github.com/CalzaAlessandro/supercharge-protein) (`v1.0.0`).**
>
> `supercharge-protein` unifies progressive protein cationization (`32` RESP templates + `JC` torsions), anionization (`28` RESP templates + `ZC` torsions), and mixed ampholytic supercharging (`3` bivalent terminal templates `ASM`/`GLM`/`LYM`) into one actively maintained package, and still provides the drop-in `cationize-protein` CLI command.
>
> Install the unified package instead:
> ```sh
> pip install git+https://github.com/CalzaAlessandro/supercharge-protein.git@v1.0.0
> ```
> This repository remains frozen in read-only mode to preserve historical citations and the Zenodo archive (`v1.2.0`).

<h1 align="center">cationize-protein</h1>

Build progressively cationized proteins and export validated structures and
force-field topologies for Amber, OpenMM, and GROMACS.
Companion of [`anionize-protein`](https://github.com/CalzaAlessandro/anionize-protein).

<p align="center">
  <a href="https://doi.org/10.5281/zenodo.24119586"><img src="https://img.shields.io/badge/Archive-10.5281%2Fzenodo.24119586-2457A7?style=flat" alt="Archive DOI: 10.5281/zenodo.24119586"></a>
  <a href="https://github.com/CalzaAlessandro/cationize-protein/actions/workflows/tests.yml"><img src="https://img.shields.io/github/actions/workflow/status/CalzaAlessandro/cationize-protein/tests.yml?branch=main&amp;style=flat&amp;label=Tests" alt="Software tests"></a>
  <a href="pyproject.toml"><img src="https://img.shields.io/badge/Python-3.11%E2%80%933.14-58616B?style=flat" alt="Python: 3.11 to 3.14"></a>
  <a href="https://github.com/CalzaAlessandro/cationize-protein/releases/tag/v1.2.0"><img src="https://img.shields.io/badge/Release-v1.2.0-2E7D32?style=flat" alt="Release: v1.2.0"></a>
  <a href="LICENSE"><img src="https://img.shields.io/badge/License-Apache--2.0-607D8B?style=flat" alt="License: Apache-2.0"></a>
</p>

<picture>
  <source media="(prefers-color-scheme: dark)" srcset="docs/images/banner_dark.webp">
  <img src="docs/images/banner.webp" width="100%" alt="Illustration of progressive protein cationization showing surface charge sites shifting from negative (−) to positive (+)">
</picture>

<a id="quick-navigation"></a>

## Contents

- [What it does](#what-it-does)
- [Install and quick start](#install)
- [Your own protein](#your-own-protein)
- [Crystal structures and docking pipelines](#crystal-structures-and-docking)
- [Settings and configuration file](#settings-and-configuration-file)
- [Built-in vs external solvers](#built-in-vs-external-solvers)
- [Speed and size](#speed-and-size)
- [Outputs](#outputs)
- [Reproducibility and ranking order](#reproducibility-and-ranking-order)
- [Documentation](#documentation)
- [Citation](#citation)

<a id="methods-and-validation"></a>
<a id="how-it-works"></a>

## What it does

Chemical cationization turns carboxylic acids (`Asp` and `Glu` side chains and
the biological C-terminus) into positively charged aminoethyl-amides
(`-C(=O)-NH-CH₂-CH₂-NH₃⁺`). Each modified site shifts formal charge from `-1` to `+1`.

Starting from a native structure, `cationize-protein` modifies one site at a
time until it reaches the cumulative levels you request (`0`, `25`, `50`, `75`,
and `100` by default):

1. **Rank** remaining carboxylates by solvent-accessible electrostatic potential
   around their oxygens and pick the most negative site.
2. **Amidate** it with a fitted RESP residue template and run a deterministic
   60° side-chain rotamer search to relieve steric clashes.
3. **Minimize** in OpenMM GBn2 implicit solvent with positional restraints on
   either native backbone/disulfides (`backbone`, MD default) or all native
   crystal heavy atoms (`heavy`, docking mode).
4. **Audit protonation** of native titratable groups with PROPKA at your target pH.

<picture>
  <source media="(prefers-color-scheme: dark)" srcset="docs/images/hsa_workflow_dark.gif">
  <img src="docs/images/hsa_workflow.gif" width="100%" alt="Text-only colored cycle at left; real HSA structures and electrostatic surfaces for each percentage, alternating with fixed illustrations of amidation, minimization and protonation">
</picture>

*HSA structures and electrostatic surfaces at each level. The three operation
panels are fixed illustrative examples ([image details](examples/HSA/README.md#figure)).*

<a id="getting-started"></a>
<a id="install"></a>

## Install and quick start

Supports Python 3.11–3.14 (3.12 recommended) on macOS and Linux. Runs **directly
out of the box** using pure-Python/OpenMM defaults (`openmm`, `coulomb`,
`ff14SB`, `propka`, `--platform auto`, `--threads auto`) with no external
executables and no interactive prompts.

### Option A: Direct install from GitHub (`pip` or `uv`)

```sh
python3.12 -m venv .venv          # or: uv venv --seed -p 3.12
source .venv/bin/activate
pip install git+https://github.com/CalzaAlessandro/cationize-protein.git

# Linux with an NVIDIA GPU (plain PyPI openmm ships CPU and Reference only):
pip install "cationize-protein[cuda] @ git+https://github.com/CalzaAlessandro/cationize-protein.git"
cationize-protein doctor
```

Note on macOS python.org installers without system CA certificates: if `fetch` reports `CERTIFICATE_VERIFY_FAILED`, run `Install Certificates.command` once or set `SSL_CERT_FILE=/etc/ssl/cert.pem`.

From a local clone (or for editable development), run `pip install .` (or
`pip install -e .`), then verify with the bundled 3-residue peptide quickstart:

```sh
git clone https://github.com/CalzaAlessandro/cationize-protein.git
cd cationize-protein
python examples/quickstart/run_quickstart.py --output-dir work/quickstart
```

### Option B: Ready-to-use Conda / Mamba (no C++ compiler needed)

Install binary OpenMM, PDBFixer, ParmEd, PROPKA, NumPy, SciPy, and
`cationize-protein` directly from `conda-forge` + GitHub:

```sh
# Core package (OpenMM + screened Coulomb + PROPKA + PDBFixer + ParmEd)
mamba env create -f https://raw.githubusercontent.com/CalzaAlessandro/cationize-protein/main/environment.yml
conda activate cationize-protein
cationize-protein doctor

# Complete bundle (+ APBS, AmberTools sander/pbsa/tleap, and RDKit)
mamba env create -f https://raw.githubusercontent.com/CalzaAlessandro/cationize-protein/main/environment-full.yml
conda activate cationize-protein-full
cationize-protein doctor
```

On shared HPC clusters where system modules export `PYTHONPATH`, run
`unset PYTHONPATH` before invoking `cationize-protein` so cluster packages do
not shadow your environment ([installation guide](docs/INSTALL.md)).

<a id="usage-and-examples"></a>
<a id="get-a-structure-or-sequence"></a>
<a id="prepare-a-protein"></a>
<a id="disulfide-verification-from-uniprot"></a>
<a id="optional-structure-modeling-for-missing-loopsresidues"></a>
<a id="run-cationization"></a>
<a id="examples"></a>
<a id="hsa-example"></a>
<a id="lysozyme-walkthrough"></a>

## Your own protein

```sh
# 1. Download a deposited PDB (and auto-linked UniProt record when unique)
cationize-protein fetch --pdb 1AKI --output downloaded

# 2. Extract clean protein coordinates (first MODEL only, conformer A/blank altLoc)
python3 -c '
from pathlib import Path
lines, in_m1 = [], True
for line in Path("downloaded/1AKI.pdb").read_text().splitlines():
    if line.startswith("MODEL "): in_m1 = line.split()[1] == "1"
    elif line.startswith("ENDMDL"):
        if in_m1: break
    elif in_m1 and (line.startswith(("SSBOND", "TER", "END"))
                    or (line.startswith("ATOM  ") and line[16] in (" ", "A"))):
        lines.append(line[:16] + (" " if line.startswith("ATOM  ") else line[16:17]) + line[17:])
Path("protein_only.pdb").write_text("\n".join(lines) + "\n")
'

# 3. Repair missing heavy atoms (PDBFixer) and assign histidines (PROPKA)
cationize-protein prepare protein_only.pdb --uniprot-record downloaded/uniprot.json --output prepared

# 4. Run progressive cationization (uses GPU if available, otherwise multi-thread CPU)
cationize-protein run --pdb prepared/protein.pdb --output series
```

`prepare` checks geometry cleanly and stops if structural decisions are needed:

| Input issue | Resolution |
|---|---|
| Solvent, ions, glycans, ligands | Strip them in step 2; re-attach [ligands](docs/COMPLEXES.md) after cationization |
| Alternate locations (`altLoc`) | Keep conformer `"A"` or `" "` (handled in step 2) |
| NMR ensembles (`MODEL`) | Keep `MODEL 1` (handled in step 2) |
| Missing loops or residues | Rebuild first with [`model`](docs/MODELING.md) (`MODELLER` or `ESMFold2`) |
| Distorted heavy-atom bond/contact | Inspect the named `(chain:resid atom1-atom2)` pairs reported by `check`/`prepare` |

<a id="crystal-structures-and-docking"></a>

## Crystal structures and docking pipelines

`cationize-protein` is safe to feed directly into docking and structure-based
design pipelines:

- **Preserve crystal binding pockets (`--restraint-atoms heavy`):** While the
  default `--restraint-atoms backbone` anchors native `N/CA/C/O` and disulfides
  for MD preparation, `--restraint-atoms heavy` restrains **every unmodified
  native crystal heavy atom**, keeping binding-pocket side chains anchored near
  crystal coordinates (`0.04 Å` heavy-atom RMSD vs `0.32 Å` with `backbone` on
  HSA `1N5U`) while letting hydrogens and grafted aminoethyl-amide chains relax.
- **Original PDB chains, numbering, and insertion codes preserved:** Multimers,
  antibodies, and numbered crystal structures (e.g., `1IGT` with 4 chains and 16
  insertion codes) retain their original chain IDs, residue numbers, and
  insertion codes across `protein.pdb` and `exports/protein.pdb`. Sequential
  renumbering (with blank insertion codes) triggers only if residue tuples
  collide or exceed PDB 4-digit limits.
- **Disordered crystal recovery without moving coordinates:**
  - If close heavy contacts in a raw crystal PDB cause PROPKA graph inference to
    fail during `prepare` (e.g., hemoglobin `1A3N`), `prepare` automatically runs
    PROPKA on a temporary lightly-relaxed copy solely for histidine pKa
    estimation while leaving `prepared/protein.pdb` heavy coordinates **untouched
    (`0.0 Å` drift)**.
  - On large crystal assemblies (e.g., `1DP0`, 63,390 atoms) where OpenMM H
    placement yields occasional stretched X–H bonds, `run` applies a fast
    deterministic H-only local relaxation (`mass = 0` on heavy atoms → `0.0 Å`
    heavy-atom drift).
- **Reliable OpenMM GBn2 convergence:** `cationize-protein` scales its public
  vector-norm force tolerance (`kcal/(mol Å)`) by `1/√3` to match OpenMM's
  component-RMS criterion and bridges across `GBn2` sulfur step
  discontinuities (`S_S < 0` on Cys/Met) with short pure steepest-descent steps
  before restarting L-BFGS.

```sh
cationize-protein run --pdb prepared/protein.pdb --output docking_receptors \
  --restraint-atoms heavy
```

<a id="options"></a>

## Settings and configuration file

### Core `cationize-protein run` flags

| Flag | What it does | Options |
|---|---|---|
| `--pdb` | Input native protein PDB (complete heavy atoms) | Path to `.pdb` (required unless `--topology`) |
| `--topology` | Start from an existing protein-only topology | Path to `.parm7`, `.prmtop`, `.top`, `.psf`, or `.xml` (requires `--coordinates`) |
| `--coordinates` | Coordinates paired with `--topology` | Path to `.rst7`, `.inpcrd`, `.gro`, `.crd`, `.pdb`, or `state.json` |
| `--output` | New run folder or verified run folder to resume | Output directory path (required unless set in `--config`) |
| `--percentages` | Cumulative modification levels to export (`0%` always saved) | Space-separated integers `0`–`100` (`25 50 75 100` default) |
| `--formats` | Force-field export formats (`protein.pdb` + OpenMM XML/JSON always kept) | `amber` (default), `openmm`, `gromacs` (one or more) |
| `--parameters` | Residue library directory for modified states | Bundled library (default) or path to custom OFF parameter directory |
| `--force-field` | Protein force field used for parameters and exports | `ff14SB` (default), `ff19SB` (with CMAP), `ff99SBildn` |
| `--protonation` | Native titratable group protonation handling at each step | `propka` (default, re-check with PROPKA), `fixed` (keep input states) |
| `--ph` | Target pH for PROPKA checks (introduced amines stay `+1`) | Float `0.0`–`14.0` (`7.4` default) |
| `--solver` | Electrostatic potential solver for site ranking | `coulomb` (default, built-in analytical), `apbs`, `pbsa` |
| `--engine` | Energy minimization engine | `openmm` (default), `amber`, `sander`, `pmemd` |
| `--restraint-atoms` | Native atoms restrained during minimization | `backbone` (default, `N/CA/C/O` + disulfides), `heavy` (all unmodified crystal heavy atoms) |
| `--platform` | OpenMM hardware platform | `auto` (default, `CUDA` → `OpenCL` → `CPU`), `CUDA`, `OpenCL`, `CPU`, `Reference` |
| `--threads` | OpenMM CPU thread count | `auto` (default, up to `8` on `CPU`, `1` with GPU) or positive integer |
| `--relaxed-ranking` / `--no-relaxed-ranking` | Re-rank remaining carboxylates after each minimization instead of planning once on the input structure | `--no-relaxed-ranking` (default, planned), `--relaxed-ranking` |
| `--site-order` | Follow a custom modification order instead of ranking | Off (default) or path to a plain-text site list (`A:42`, `A:585:terminal`), `chain,residue[,group]` CSV, or saved `SITE_ORDER.csv` |
| `--export-every-step` / `--no-export-every-step` | Export and validate topologies at every substitution step | `--no-export-every-step` (default, `--percentages` only), `--export-every-step` |
| `--verbose` | Print debug-level diagnostic logs | Off (default) or `--verbose` |
| `--config` | Load settings from a TOML file (CLI flags override file values) | Path to `.toml` file |
| `--init-config` | Write an annotated TOML configuration template and exit | New `.toml` path |
| `--write-config` | Save resolved run settings to a TOML file (`OUTPUT/run.toml` is always saved) | New `.toml` path |

<details>
<summary><b>Advanced physics, solver, and minimizer flags (<code>cationize-protein run</code>)</b></summary>

| Flag | What it does | Options |
|---|---|---|
| `--probe-radius` | Cationic probe Lennard-Jones half-`Rmin` for accessible sampling | Positive float in Å (`1.369` default) |
| `--sampling-spacing` | Lattice spacing inside sampling spheres (alias `--grid-spacing`) | Positive float in Å (`1.0` default) |
| `--sphere-radius` | Sampling sphere radius around carboxyl oxygens | Positive float in Å (`5.0` default) |
| `--temperature` | Electrostatic temperature for Debye screening and Boltzmann weights | Positive float in K (`298.0` default) |
| `--solvent-dielectric` | Relative permittivity of bulk solvent | Positive float (`78.5` default) |
| `--salt` | Monovalent ionic strength for electrostatic screening | Non-negative float in M (`0.15` default) |
| `--solute-dielectric` | Interior protein dielectric for `apbs` / `pbsa` | Positive float (`2.0` default) |
| `--pb-ion-radius` | Stern electrolyte exclusion radius for `apbs` / `pbsa` | Non-negative float in Å (`2.0` default) |
| `--pb-spacing` | Maximum fine-grid spacing for `apbs` / `pbsa` | Positive float in Å (`0.75` default) |
| `--apbs` | Explicit APBS binary path or command name | Auto-detected (default) or executable path/name |
| `--pbsa` | Explicit Amber PBSA binary path or command name | Auto-detected (default) or executable path/name |
| `--pbsa-nonlinear` / `--no-pbsa-nonlinear` | Solve nonlinear PB in `pbsa` instead of linear ICCG | `--no-pbsa-nonlinear` (default, linear), `--pbsa-nonlinear` |
| `--keep-maps` / `--no-keep-maps` | Keep per-step APBS/PBSA `.dx` electrostatic grids | `--no-keep-maps` (default), `--keep-maps` |
| `--engine-executable` | Explicit serial `sander` or `pmemd` executable path | Auto-detected (default) or executable path/name |
| `--restraint` | Harmonic positional restraint force constant on selected native atoms | Non-negative float in kcal/(mol Å²) (`10.0` default) |
| `--tolerance` | Vector-norm RMS force convergence target (scaled by `1/√3` for OpenMM) | Positive float in kcal/(mol Å) (`0.1` default) |
| `--max-iterations` | Maximum minimizer steps per modification | Positive integer (`20000` default) |
| `--beam-width` | Steric rotamer search beam width per substitution | Positive integer (`8` default) |

</details>

<details>
<summary><b>Subcommands: <code>fetch</code>, <code>check</code>, <code>prepare</code>, <code>model</code>, <code>doctor</code>, and <code>parameterize</code></b></summary>

| Command | Key flags | What it does | Options |
|---|---|---|---|
| `fetch` | `--pdb`, `--uniprot`, `--output` | Download deposited PDB and/or UniProt JSON, FASTA, and disulfide tables | `--output` (required), `--pdb` (`4-char ID`), `--uniprot` (accession/name) |
| `check` | `PDB`, `--json` | Read-only geometry, chain, disulfide proximity, and atom-order check | Positional `PDB` (required), `--json PATH` (optional) |
| `prepare` | `PDB`, `--output`, `--ph`, `--protonation`, `--uniprot-record` | Repair missing heavy atoms (PDBFixer), verify UniProt disulfides, assign His (PROPKA) | `--output` (required), `--protonation propka` (default) or `fixed`, `--ph` (`7.4` default), `--uniprot-record JSON` |
| `model` | `--method`, `--fasta`, `--output`, `--pdb`, `--python`, `--esmfold-model`, `--model-revision`, `--device` | Optional full-length modeling of missing loops/residues before `prepare` | `--method modeller` or `esmfold`, `--esmfold-model fast` (default) or `full`, `--model-revision` (`main` default), `--device auto` (default), `cpu`, `cuda` |
| `doctor` | `--json` | Inspect installed Python runtime, GPU platforms, force fields, and external binaries | Text summary (default) or `--json` |
| `parameterize` | `--project`, `--names` | Develop custom modified residue templates sequentially (requires `[parameterization]`) | `--project DIR` (required), `--names ...` (all `28` fitted states default) |

</details>

Keep repeatable workflows in one portable TOML file (every run automatically
saves `series/run.toml` with portable relative paths):

```sh
cationize-protein run --init-config run.toml
cationize-protein run --config run.toml
cationize-protein run --config run.toml --restraint-atoms heavy --no-relaxed-ranking --output docking_series
```

Explicit CLI flags—including `--no-relaxed-ranking`, `--no-export-every-step`,
`--no-keep-maps`, and `--no-pbsa-nonlinear`—override `true` values in
`run.toml`. Detailed explanations of each flag live in
[docs/REFERENCE.md](docs/REFERENCE.md).

### Custom experimental site order (`--site-order`)

If you have experimental reactivity data (for example, MS mapping or site-directed
modification priorities) and want to prescribe the exact order of modified sites,
pass `--site-order PATH` (or `selection.site_order` in `run.toml`). Three file
formats are accepted:

- **Plain-text list** (one site per line; blank lines and `#` comments ignored):
  ```text
  # Preferred modification order (PDB chain:residue[:side|terminal])
  A:56
  A:GLU60
  A:585:terminal
  ```
  Single-chain proteins can omit the chain (`ASP56`, `60`, `585:terminal`). For a
  C-terminal `ASP`/`GLU` with both side-chain and terminal carboxylates unmodified,
  append `:side` or `:terminal` to disambiguate.
- **Custom CSV** with a `residue` column and optional `step`, `chain`,
  `residue_name`, and `group` (`side` or `terminal`) columns:
  ```csv
  chain,residue,group
  A,56,side
  A,60,side
  A,585,terminal
  ```
- **Saved `SITE_ORDER.csv`** from a previous run (`step,candidate_id,...`) for exact
  replay.

Every entry is validated against the input structure before minimization begins.
If the file lists fewer sites than the highest requested percentage, the listed
sites are applied first and any remaining steps fall back to the built-in ranking
rule.

<a id="built-in-vs-external-solvers"></a>
<a id="optional-external-software"></a>

## Built-in vs external solvers

By default, `cationize-protein` pairs OpenMM GBn2 minimization (`--engine openmm`)
with the analytical screened-Coulomb potential (`--solver coulomb`). This
zero-dependency path requires no external installs and eliminates per-site
3D finite-difference grids, enabling incremental potential updates that rank
large proteins orders of magnitude faster.

Optional external solvers (`--solver apbs`, `--solver pbsa`, and Amber
`--engine amber` / `sander` / `pmemd`) solve the linear or nonlinear
Poisson–Boltzmann equation with explicit solute/solvent dielectric boundaries
(`ε_in = 2`, `ε_out = 78.5`). Across exposed surface carboxylates, `coulomb`,
`apbs`, and `pbsa` show strong ranking agreement; use `apbs` or `pbsa` when
buried or cleft-embedded sites with strong dielectric focusing matter, noting
higher runtime (`O(L³/h³)` in grid points), higher memory footprint, and the
external install ([docs/OPTIONAL_SOFTWARE.md](docs/OPTIONAL_SOFTWARE.md)).

### Accuracy, speed, and workflow trade-offs

| Choice | Fast default | Higher physical detail / constraint | Measured trade-off |
|---|---|---|---|
| Electrostatics solver | `coulomb` (analytical, incremental) | `apbs` or `pbsa` (3D PB grid) | On 129-aa `1AKI` (16-core CPU): planning takes `0.96 s` (`coulomb`, `250 MiB` RSS) vs `8.4 s` (`apbs`, ~9× slower planning, `576 MiB` RSS) and `12.3 s` (`pbsa`, ~13× slower planning); `--relaxed-ranking` multiplies PB cost across every step |
| Hardware / platform | `--platform auto` (`CUDA` / `OpenCL`) | `--platform CPU` (`--threads auto` or `1`) | GPU cuts 1-step minimization on HSA `1N5U` to `33.3 s` (M3 Pro `OpenCL`) / `42.0 s` (L40S `CUDA`) vs `456.7 s` (M3 Pro 8-thread `CPU`); 16-thread vs 1-thread CPU is ~6.7–6.9× faster (`1UBQ`: `130.6 s` vs `870.2 s`; `1AKI`: `225.1 s` vs `1,559.4 s`) |
| Minimization engine | `openmm` (GPU or multi-thread CPU) | `sander` / `pmemd` (serial Amber) | Native Amber GBn2 runs single-threaded CPU: `1KF5` 1 step takes `93.3 s` (`sander`, vs `51.3 s` for all 11 steps on L40S `CUDA`); `1UBQ` 1 step takes `65.4 s` (`pmemd`) / `73.2 s` (`sander`) vs `30.6 s` (OpenMM 16-core CPU) / `4.8 s` (M3 Pro GPU) |
| Ranking strategy | `planned` (input structure) | `--relaxed-ranking` (each minimum) | `planned` repeats identically across CPUs/GPUs and uses incremental `coulomb`; on `1UBQ`, `planned` vs `--relaxed-ranking` agrees strongly (Kendall `τ = 0.88`, `p = 5.3 × 10⁻⁶`, 100% set overlap at 75–100%) |
| Restraints | `--restraint-atoms backbone` | `--restraint-atoms heavy` | `heavy` anchors crystal side chains at `0.04–0.07 Å` RMSD (vs `0.32–0.37 Å`) and converges slightly faster (`1N5U`: `29.1 s` vs `33.3 s`) |
| Force field | `ff14SB` | `ff19SB` (with backbone CMAP) | `ff19SB` adds backbone CMAP terms (exported to Amber/OpenMM/GROMACS) at ~10% runtime overhead (`1UBQ` full, 16-core CPU: `150.0 s` vs `135.7 s`) |

## Speed and size

Default planned mode picks a GPU (`CUDA`/`OpenCL`) or up to 8 CPU threads via
`--platform auto`, evaluates only modified residue nonbonded terms in `O(1)`
during planning, incrementally updates screened-Coulomb potentials across
unaffected sites, validates exports on multi-threaded CPU (with `Reference`
float64 fallback), collapses duplicate Amber `parm7` dihedral types,
deduplicates PROPKA mappings, writes compact JSON, and hardlinks stage
checkpoints.

Measured on **Apple M3 Pro** (`--platform auto`, OpenCL GPU + multi-threaded CPU,
`coulomb`, `ff14SB`, `propka`, December 2026):

| System | Residues | Atoms | Wall time (base + 1 step) | Full / multi-step wall time | On-disk size (`du -sk`) | Notes |
|---|---|---|---|---|---|---|
| Crambin (`1CRN`) | 46 | 642 | 3.0 s | 6.7 s (all 4 steps) | 8.0 MiB (1 step) / 15.6 MiB (full) | 3.0× less disk |
| Ubiquitin (`1UBQ`) | 76 | 1,231 | 4.8 s | 18.0 s (all 12 steps) | 14.2 MiB (1 step) / 55.8 MiB (full) | 3.0× less disk |
| RNase A (`1KF5`) | 124 | 1,856 | 7.5 s | 38.4 s (all 11 steps, 3 formats) / 23.5 s (`heavy`) | 84.4 MiB (3 formats) / 64.8 MiB (`heavy`) | 4 disulfides; `heavy` RMSD `0.07 Å` vs `0.37 Å` (`backbone`) |
| Lysozyme (`1AKI`) | 129 | 1,960 | 6.9 s | 23.6 s (all 10 steps) | 22.1 MiB (1 step) / 78.4 MiB (full) | 3.0× less disk |
| Hemoglobin (`1A3N`) | 572 | 8,988 | 33.9 s | — | 94.9 MiB | Direct `prepare`: 9.9 s, `0.0 Å` heavy drift |
| HSA (`1N5U`) | 585 | 9,228 | 33.3 s (29.1 s `heavy`) | 98.0 s (10 steps planned) | 102.1 MiB (1 step) / 261.6 MiB (10 steps) | 3.3× less disk; `heavy` RMSD `0.04 Å` |
| IgG2a (`1IGT`) | 1,316 | 20,149 | 109.6 s | — | 222.6 MiB | 16/16 insertion codes kept; 297 `parm7` dihedral types (from 53,549) |
| α-Hemolysin (`7AHL`) | 2,051 | 32,305 | 224.2 s | — | 355.8 MiB | 3.3× less disk; 273 `parm7` dihedral types (from 85,036) |
| β-Galactosidase (`1DP0`) | 4,044 | 63,390 | 874.2 s | — | 737.5 MiB | 3.5× less disk (from 2.6 GiB); `prepare` 108.3 s; 288 dihedral types |

Measured on **NVIDIA L40S (`CUDA`)** (`openmm 8.6.1`, `openmm-cuda-12`, AmberTools 25):

| System | Configuration | Wall time | On-disk size (`du -sk`) |
|---|---|---|---|
| RNase A (`1KF5`) | Full 0–100% (11 steps, `amber + openmm + gromacs`, `--platform auto` → `CUDA`) | 51.3 s | 86.0 MiB |
| RNase A (`1KF5`) | Full 0–100% (`ff19SB`, `--restraint-atoms heavy`, `CUDA`) | 31.1 s | 68.4 MiB |
| RNase A (`1KF5`) | 1 step (`--solver pbsa`, `--platform CUDA`) | 19.4 s | 20.8 MiB |
| RNase A (`1KF5`) | 1 step (`--engine sander`, serial CPU) | 93.3 s | 22.1 MiB |
| HSA (`1N5U`) | 1 step (`CUDA`) / 10 steps planned (`CUDA`) | 42.0 s / 119.2 s | 101.2 MiB / 262.3 MiB |
| IgG2a (`1IGT`) | 1 step (`CUDA`, vs 1,868.3 s pre-optimization 64-core CPU) | 96.7 s | 223.7 MiB |

For exact bit-for-bit reproducibility on one machine during `--relaxed-ranking`,
pass `--platform CPU --threads 1`; otherwise default planned ranking on the
input structure already repeats identically across platforms and GPUs, or replay
`SITE_ORDER.csv` with `--site-order`.

<a id="data-and-files"></a>
<a id="find-your-files"></a>
<a id="add-a-ligand"></a>

## Outputs

| What you need | Where to find it (example: 25%) |
|---|---|
| Structure for inspection or docking | `25/protein.pdb` (or `25/exports/protein.pdb`, identical crystal numbering) |
| Amber | `25/exports/system.parm7`, `system.rst7` |
| OpenMM | `25/exports/system.xml`, `state.json` |
| GROMACS (`--formats gromacs`) | `25/exports/system.top`, `system.gro`, `protein.itp`, `forcefield.itp` |
| Resolved portable run settings | `run.toml` (resumable with `--config run.toml`) |
| Order of substituted carboxylates | `SITE_ORDER.csv` (replay with `--site-order`) |
| Modified residue OFF templates & torsions | `residue_templates/ASC.lib`, `GLC.lib`, …, `cationize_torsions.frcmod` |
| Complete protein parameters | `25/exports/protein.lib`, `parameters.frcmod`, `PARAMETERS.json` |

[Full layout and reuse](docs/OUTPUTS.md) ·
[Protein–ligand assembly](docs/COMPLEXES.md)

<a id="limits-to-know-before-using-results"></a>

## Reproducibility and ranking order

By default, carboxylate modification order is planned on the supplied structure
before minimization so GPU and multi-thread floating-point differences never
alter site selection across machines. Pass `--relaxed-ranking` to re-rank after
every minimization step, or replay any saved `SITE_ORDER.csv` identically on any
platform with `--site-order`. For methodological background and solver
benchmarks, see [methods](docs/METHODS.md) and [validation](docs/VALIDATION.md).

<a id="residue-parameters"></a>
<a id="software-and-references"></a>

## Documentation

| Topic | Guide |
|---|---|
| First example | [Quickstart](docs/QUICKSTART.md) |
| Installation (GitHub, Conda/Mamba, venv) | [Install](docs/INSTALL.md) |
| All commands and flags | [Command reference](docs/REFERENCE.md) |
| Protein preparation, retrieval, modeling | [Preparation](docs/PDB_PREPARATION.md) · [Fetch](docs/FETCH.md) · [Modeling](docs/MODELING.md) |
| Residue library and force fields | [Parameters](docs/PARAMETERS.md) · [Force fields](docs/FORCE_FIELDS.md) |
| Outputs and ligands | [Outputs](docs/OUTPUTS.md) · [Complexes](docs/COMPLEXES.md) |
| APBS, Amber, GROMACS, MODELLER, ESMFold2 | [Optional software](docs/OPTIONAL_SOFTWARE.md) |
| Methods and limits | [Methods](docs/METHODS.md) · [Validation](docs/VALIDATION.md) |
| Software and primary references | [References](docs/REFERENCE.md#software-and-references) |
| What changed | [Changelog](CHANGELOG.md) |

## Citation

If you use this software or its parameter libraries, cite the archived release:

Alessandro Calza (2026). *cationize-protein*, version 1.2.0.
[DOI: 10.5281/zenodo.24119586](https://doi.org/10.5281/zenodo.24119586).

Citation metadata: [CITATION.cff](CITATION.cff).

<details>
<summary>BibTeX</summary>

```bibtex
@software{Calza2026CationizeProtein,
  author = {Alessandro Calza},
  title = {cationize-protein},
  version = {1.2.0},
  year = {2026},
  doi = {10.5281/zenodo.24119586},
  url = {https://github.com/CalzaAlessandro/cationize-protein}
}
```

</details>

## Contributing

See [CONTRIBUTING.md](CONTRIBUTING.md) for setup and checks. Report problems or
propose changes through
[GitHub Issues](https://github.com/CalzaAlessandro/cationize-protein/issues) and
include the command that failed.

## Acknowledgements

This work was developed within the **NanoBio Interface Lab** at the Department
of Chemistry "Giacomo Ciamician," Alma Mater Studiorum – University of Bologna,
and the Preclinical & Translational Research in Oncology lab (PRO), IRCCS
Azienda Ospedaliero–Universitaria di Bologna.

## License

This software, its bundled residue parameter libraries, example structures, and
documentation are released under the
[Apache License, Version 2.0 (Apache-2.0)](LICENSE). Third-party software and
reference force fields retain their original terms and attribution.
