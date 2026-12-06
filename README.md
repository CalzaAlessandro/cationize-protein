<h1 align="center">cationize-protein</h1>

Build progressively cationized proteins and export structures and parameters
for Amber, OpenMM or GROMACS.

<p align="center">
  <a href="https://doi.org/10.5281/zenodo.24119586"><img src="https://img.shields.io/badge/Archive-10.5281%2Fzenodo.24119586-2457A7?style=flat" alt="Archive DOI: 10.5281/zenodo.24119586"></a>
  <a href="https://github.com/CalzaAlessandro/cationize-protein/actions/workflows/tests.yml"><img src="https://img.shields.io/github/actions/workflow/status/CalzaAlessandro/cationize-protein/tests.yml?branch=main&amp;style=flat&amp;label=Tests" alt="Software tests"></a>
  <a href="pyproject.toml"><img src="https://img.shields.io/badge/Python-3.11%E2%80%933.14-58616B?style=flat" alt="Python: 3.11 to 3.14"></a>
  <img src="https://img.shields.io/badge/Status-Active%20development-9A6700?style=flat" alt="Status: active development">
  <a href="LICENSE"><img src="https://img.shields.io/badge/License-Apache--2.0-607D8B?style=flat" alt="License: Apache-2.0"></a>
</p>

<picture>
  <source media="(prefers-color-scheme: dark)" srcset="docs/images/banner_dark.webp">
  <img src="docs/images/banner.webp" width="100%" alt="Illustration of progressive protein cationization with explicit aminoethyl-amide side chains and schematic charge sites">
</picture>

<a id="quick-navigation"></a>

## Contents

- [What it does](#what-it-does)
- [Quick start](#quick-start)
- [Your own protein](#your-own-protein)
- [Settings and configuration file](#settings-and-configuration-file)
- [Speed and size](#speed-and-size)
- [Outputs](#outputs)
- [Limits to know before using results](#limits-to-know-before-using-results)
- [Documentation](#documentation)
- [Citation](#citation)

> [!NOTE]
> Parameters, charges and topologies are preliminary. Read the
> [validation notes](docs/VALIDATION.md) before using them in simulations.

<a id="methods-and-validation"></a>
<a id="how-it-works"></a>

## What it does

Chemical cationization turns carboxylic acids (`Asp` and `Glu` side chains and
the biological C-terminus) into positively charged aminoethyl-amides
(`-C(=O)-NH-CH₂-CH₂-NH₃⁺`). Each modified site goes from `-1` to `+1`.

The program modifies one site at a time until it reaches the percentages you ask
for (`0`, `25`, `50`, `75` and `100` by default):

1. **Rank** the remaining carboxyl groups by the electrostatic potential around
   them and take the most negative accessible one.
2. **Amidate** it with a fitted RESP residue template and rotate side-chain
   bonds to relieve clashes. The backbone and disulfides stay fixed.
3. **Minimize** in implicit solvent (GBn2) with restraints on the native backbone.
4. **Check protonation** of native residues with PROPKA at your pH.

<picture>
  <source media="(prefers-color-scheme: dark)" srcset="docs/images/hsa_workflow_dark.gif">
  <img src="docs/images/hsa_workflow.gif" width="100%" alt="Text-only colored cycle at left; real HSA structures and electrostatic surfaces for each percentage, alternating with fixed illustrations of amidation, minimization and protonation">
</picture>

*HSA structures and electrostatic surfaces at each level. The three operation
panels are fixed illustrative examples ([image details](examples/HSA/README.md#figure)).*

<a id="getting-started"></a>
<a id="install"></a>

## Quick start

You need Python 3.11 to 3.14 (3.12 recommended) on macOS or Linux. Windows is
not supported, and OpenMM has no stable build for Python 3.15 yet.

```bash
git clone https://github.com/CalzaAlessandro/cationize-protein.git
cd cationize-protein
python3.12 -m venv .venv          # or: uv venv --seed -p 3.12
source .venv/bin/activate
python -m pip install .
python examples/quickstart/run_quickstart.py --output-dir work/quickstart
```

The example cationizes an Asp–Glu–Leu peptide in a few seconds and needs no
external programs ([expected output](docs/QUICKSTART.md)). ParmEd has no
prebuilt wheel, so installation needs a C++ compiler on systems that lack one.
Conda and the bootstrap script are described in [docs/INSTALL.md](docs/INSTALL.md).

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
# 1. Download a deposited structure (optional)
cationize-protein fetch --pdb 1AKI --output downloaded

# 2. Keep one clean protein model
grep -E '^(ATOM  |TER|END|SSBOND)' downloaded/1AKI.pdb > protein_only.pdb

# 3. Add missing heavy atoms and assign histidines
cationize-protein prepare protein_only.pdb --output prepared

# 4. Cationize
cationize-protein run --pdb prepared/protein.pdb --output series
```

`prepare` stops, and tells you why, when the input needs a decision from you:

| Your PDB has | What to do |
|---|---|
| Water, ions, ligands, glycans | Remove them (step 2). Add [ligands](docs/COMPLEXES.md) after cationization |
| Alternate locations (`altLoc`) | Keep one conformer |
| Several models (NMR) | Keep one model |
| Missing residues or loops | Build them first with [`model`](docs/MODELING.md) (MODELLER or ESMFold2) |
| Atoms close enough to look bonded | Fix the contacts; the error names the atom pairs |

To verify disulfides against UniProt, add
`--uniprot-record downloaded/uniprot.json` to `prepare`.
[Preparation details](docs/PDB_PREPARATION.md) ·
[Lysozyme walkthrough](docs/REFERENCE.md#lysozyme-walkthrough) ·
[Precomputed HSA series](examples/HSA/README.md)

<a id="options"></a>

## Settings and configuration file

| Setting | Default | Flag |
|---|---|---|
| Saved levels | 25, 50, 75, 100 (and always 0) | `--percentages 10 60 100` |
| pH and protonation | 7.4, `propka` | `--ph`, `--protonation fixed` |
| Electrostatics | `coulomb` (screened, built in) | `--solver apbs` or `pbsa` |
| Protein force field | `ff14SB` | `--force-field ff19SB` or `ff99SBildn` |
| Minimizer | OpenMM, CPU, 1 thread | `--platform auto`, `--threads 8`, `--engine amber` |
| Exports | `amber` | `--formats amber openmm gromacs` |

You can keep all settings in one readable file:

```sh
cationize-protein run --init-config run.toml   # write an annotated template
cationize-protein run --config run.toml        # run it
cationize-protein run --config run.toml --ph 6.5 --output series_ph65
```

Command-line flags override the file. Every run also writes its resolved
settings to `series/run.toml`. Repeating the same command resumes an
interrupted run after checking the saved files. All flags are listed in the
[command reference](docs/REFERENCE.md#options).

## Speed and size

By default the minimizer uses one CPU thread. For proteins beyond a few hundred
residues, select a GPU or more threads:

```sh
cationize-protein run --pdb prepared/protein.pdb --output series --platform auto
cationize-protein run --pdb prepared/protein.pdb --output series --threads 8
```

Wall time for the baseline plus one substitution, December 2026:

| System | Residues | Atoms | Apple M3 Pro (OpenCL) | NVIDIA L40S (CUDA) | Disk per saved level |
|---|---|---|---|---|---|
| Crambin (1CRN) | 46 | 642 | 4 s | 11 s | 6 MB |
| Lysozyme (1AKI) | 129 | 1,960 | 9 s | 15 s | 17 MB |
| HSA (1N5U) | 585 | 9,228 | 46 s | 57 s | 80 MB |
| IgG (1IGT) | 1,316 | 20,149 | 2.6 min | 2.8 min | 180 MB |
| α-Hemolysin heptamer (7AHL) | 2,051 | 32,305 | 5.6 min | 5.8 min | 290 MB |

One force evaluation for HSA took 0.95 ms on the L40S and 19.5 ms on the M3 Pro.
The end-to-end times are close because parameter assignment, exports and PROPKA
run on the CPU, and the cluster wrote to a network home folder. The complete HSA
series (99 substitutions, five saved levels) took 20 minutes and 5.2 GB on the
M3 Pro.

On the CPU, one GBn2 force evaluation for HSA took 17.8 s with one thread and
1.1 s with 16 threads on an AMD EPYC 9754, so use `--threads` when there is no GPU.

Intermediate substitutions are minimized and checked, but parameter files are
written only at the percentages you ask for. Add `--export-every-step` to keep
them all.

Results on one CPU thread repeat exactly on the same machine. GPU and
multi-thread runs, and different operating systems, give slightly different
coordinates.

<a id="data-and-files"></a>
<a id="find-your-files"></a>
<a id="add-a-ligand"></a>

## Outputs

| What you need | Where to find it (example: 25%) |
|---|---|
| Structure for inspection or docking | `25/protein.pdb` |
| Amber | `25/exports/system.parm7`, `system.rst7` |
| OpenMM | `25/exports/system.xml`, `state.json` |
| GROMACS (`--formats gromacs`) | `25/exports/system.top`, `system.gro`, `protein.itp`, `forcefield.itp` |
| Order of the substituted carboxyl groups | `SITE_ORDER.csv` (replay with `--site-order`) |
| One modified residue (Amber OFF) | `residue_templates/ASC.lib`, `GLC.lib`, … |
| Whole-protein library and parameters | `25/exports/protein.lib`, `parameters.frcmod`, `PARAMETERS.json` |

[Full layout and reuse](docs/OUTPUTS.md) ·
[Protein–ligand assembly](docs/COMPLEXES.md)

## Limits to know before using results

- **Site ranking is a model.** The default solver is a screened Coulomb
  approximation. It chooses sites; it does not predict reaction rates.
- **The order is planned on the input structure.** By default the carboxylate order
  is computed before any minimization, from the structure you supply (a crystal
  structure is fine), so it does not depend on the platform, GPU or thread count.
  It ignores relaxation between substitutions. `--relaxed-ranking` ranks each
  step on the minimized structure instead; GPU and multithreaded runs can then
  differ between launches, and `--site-order SITE_ORDER.csv` repeats a series
  ([details](docs/METHODS.md#progressive-site-ranking-and-steric-relaxation)).
- **Parameters are preliminary.** The 32 residue states carry fitted RESP charges
  with transferred bonded terms ([methods](docs/METHODS.md),
  [validation](docs/VALIDATION.md)).

<a id="residue-parameters"></a>
<a id="optional-external-software"></a>
<a id="software-and-references"></a>

## Documentation

| Topic | Guide |
|---|---|
| First example | [Quickstart](docs/QUICKSTART.md) |
| Installation | [Install](docs/INSTALL.md) |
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

Alessandro Calza (2026). *cationize-protein*, version 0.1.0.
[DOI: 10.5281/zenodo.24119586](https://doi.org/10.5281/zenodo.24119586).

Citation metadata: [CITATION.cff](CITATION.cff).

<details>
<summary>BibTeX</summary>

```bibtex
@software{Calza2026CationizeProtein,
  author = {Alessandro Calza},
  title = {cationize-protein},
  version = {0.1.0},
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

This software, its bundled residue parameter libraries, example structures and
documentation are released under the
[Apache License, Version 2.0 (Apache-2.0)](LICENSE). Third-party software and
reference force fields retain their original terms and attribution.
