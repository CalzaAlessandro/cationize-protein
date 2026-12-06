# Installation

Use Python 3.12 if available. The package supports Python 3.11 to 3.14 on macOS
and Linux. Python 3.15 waits for a stable OpenMM build. ParmEd is
distributed as source, so a system without a C++ compiler needs one installed.
The README uses a plain `venv` with `pip install .`; the bootstrap script and
Conda below are alternatives.

## Python install from GitHub or local checkout (`pip` / `uv`)

Install directly from GitHub into Python 3.11–3.14 (3.12 recommended):

```sh
python3.12 -m venv .venv          # or: uv venv --seed -p 3.12
source .venv/bin/activate
pip install git+https://github.com/CalzaAlessandro/cationize-protein.git

# Linux with NVIDIA CUDA 12 (plain PyPI openmm ships CPU and Reference only):
pip install "cationize-protein[cuda] @ git+https://github.com/CalzaAlessandro/cationize-protein.git"
cationize-protein doctor
```

Or using `install.py` from a cloned checkout (`python3 install.py --with-apbs`
also downloads the pinned official APBS release into `.tools/` on x86_64
Linux/macOS):

```sh
python3 install.py
source .venv/bin/activate
cationize-protein doctor
```

The installer creates `.venv` and installs this package, its residue library,
NumPy, SciPy, ParmEd, OpenMM, PROPKA and PDBFixer. It does not change the system
Python or shell startup files. On shared HPC clusters where modules set
`PYTHONPATH`, run `unset PYTHONPATH` before using the environment.

## Conda / Mamba (zero compiler, ready to use)

Both Conda environment files install prebuilt binary dependencies from
`conda-forge` (eliminating any C++ compiler requirement for ParmEd/OpenMM) plus
`cationize-protein` from GitHub:

```sh
# Core runtime (OpenMM, PDBFixer, PROPKA, ParmEd, screened Coulomb, 32 templates)
mamba env create -f https://raw.githubusercontent.com/CalzaAlessandro/cationize-protein/main/environment.yml
conda activate cationize-protein
cationize-protein doctor

# Complete bundle (+ APBS, AmberTools sander/pbsa/tleap, and RDKit)
mamba env create -f https://raw.githubusercontent.com/CalzaAlessandro/cationize-protein/main/environment-full.yml
conda activate cationize-protein-full
cationize-protein doctor
```

When developing inside a local clone, install editable on top of the active
Conda environment with `pip install --no-deps -e .`.

Both installation methods include the default calculation: OpenMM
minimization (`--platform auto`, `--threads auto`), screened-Coulomb site
ranking and `ff14SB` parameters. Screened Coulomb is an approximation; choose
`--solver apbs` or `--solver pbsa` explicitly when you need Poisson-Boltzmann
electrostatics.

## External programs

Python installation completes even if the following programs are absent:

| Program | Needed for | Search locations |
|---|---|---|
| Amber `sander` or `pmemd` | Optional serial Amber minimization | `AMBERHOME/bin`, then `PATH` |
| Amber `pbsa` | Optional Poisson-Boltzmann solver | `AMBERHOME/bin`, then `PATH` |
| APBS | Optional Poisson-Boltzmann solver | Project `.tools/apbs/bin/apbs`, then `PATH` |
| GROMACS `gmx` or `gmx_mpi` | Running GROMACS calculations | `PATH` |
| MODELLER | Optional native comparative model from PDB + FASTA | Explicit Python variable, otherwise active Python and Python interpreters on `PATH` |
| ESMFold2 | Optional native prediction from FASTA | Explicit Python variable, otherwise active Python and Python interpreters on `PATH` |

OpenMM minimization and all three export formats work without Amber or
GROMACS executables. Gaussian and Amber parameter-development tools are only
needed to develop new fitted templates. They are not required to use the
accepted library.

Follow the [optional software installation tutorial](OPTIONAL_SOFTWARE.md)
for APBS, AmberTools/Amber, GROMACS, MODELLER and ESMFold2. It provides Conda
and non-Conda choices, separate modeling environments, hardware choices for
PyTorch and checks for each installation.

After installation, run `cationize-protein doctor` again. Detection is repeated,
so reinstalling this package is unnecessary. `doctor` checks installed code;
it does not validate a MODELLER licence, download ESMFold2 weights or prove GPU
execution. See [optional modeling](MODELING.md) for modeling commands, outputs
and the limits of the short-fragment functional validation.

A requested solver or engine must be available before that calculation starts.
The program never substitutes a different electrostatic model automatically.
`--solver coulomb` selects the included screened-Coulomb approximation.

## Default execution settings

`cationize-protein run` launches directly without interactive terminal prompts
using OpenMM (`--platform auto`, `--threads auto`), screened Coulomb (`--solver coulomb`),
`--force-field ff14SB`, `--protonation propka`, and `--restraint-atoms backbone`:

```sh
cationize-protein run --pdb prepared/protein.pdb --output series
```

Use `--solver apbs` or `--solver pbsa` after installing the chosen external
solver (or install `environment-full.yml`). A resumed run uses its recorded
scientific choices in `RUN.json`. Probe radius defaults to 1.369 Å.

## Check an installation without changing it

```sh
python3 install.py --check
cationize-protein doctor
```

`install.py --check` does not install packages. `doctor` reports Python
packages and external executables. The installer returns success when the
Python runtime is complete; a missing selected external solver is reported
separately. Optional JSON output is available with `--json`.

The installation environment is in `.venv`; any separately installed private
APBS bundle is under `.tools/apbs`. Inputs and calculation outputs are stored
outside these directories. Preserve unrelated files when removing an
installation.
