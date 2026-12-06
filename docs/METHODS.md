# Parameterization and electrostatic ranking

See the [residue-parameter guide](PARAMETERS.md) for library files, capped-model
construction and instructions for extending the chemical-state catalog.

## Chemistry and charge states

The target reaction replaces one carboxylate oxygen by an ethylenediamine
amide, yielding `-C(=O)-NH-CH2-CH2-NH3+`. The introduced ammonium is held
protonated. Carboxylates on Asp/Glu side chains and biological C termini
are distinct candidate groups. N-terminal, C-terminal, histidine-tautomer,
thiolate and disulfide contexts have separate templates where needed.

The 32-state catalog covers the 20 standard amino acids at the C terminus,
with HIE as the default histidine tautomer, plus HID/HIP and CYX/CYM
variants; internal and N-terminal Asp/Glu side-chain products; and
C-terminal acidic residues with side-only or both carboxyls modified.
Unmodified ASH/GLH states retain their acid hydrogen and remain chemical
carboxyl candidates. State transitions on already amidated products need an
explicit matching fitted template. Unsupported post-translational modifications
are rejected.

## Capped quantum models and RESP

Native geometry, atom types and cap charges are read from the installed
Amber definitions. Internal residues use ACE/NME caps, N-terminal residues
use NME, and C-terminal residues use ACE. For the disulfide variant an
explicit neutral ACE-CYX-NME partner preserves the S-S bond. Caps and this
partner retain their standard charges during fitting. Existing four HSA
fits are preserved exactly under the renamed identifiers.

For each new template, two initial backbone conformations are optimized
with Gaussian at HF/6-31G(d), using a frozen backbone torsion and frozen
heteroatom-H bond lengths to preserve the selected protonation state.
These constraints are part of this implementation's model; the resulting
geometries are not fully unconstrained gas-phase minima. Merz-Kollman ESP
samples feed two-stage, two-conformer RESP. Equivalent atom charges are
shared across conformers. Element identities in RESP inputs are checked
against explicit atomic numbers, independently of the exported atom names.

The reacted carbonyl uses the ff14SB C/O amide types. Other inherited
types are preserved, with protein atom types assigned to the introduced
amide, methylenes and ammonium. Bond, angle, torsion and Lennard-Jones
terms are transferred by chemical analogy from the protein force field.
No GAFF parameter assignment or new QM torsion fitting is performed.

Acceptance requires normal Gaussian termination, completed optimization
and ESP generation; intact bonds/protonation and inherited stereochemistry;
fixed cap charges; equivalent conformer charge sets; the expected residue
charge within 3 × 10⁻⁵ e; finite ESP relative RMS below the documented 0.30
screen; complete ff14SB capped-model parameters in tleap; and finite
OpenMM energies/forces with exact fitted charge retention in both ff14SB
and GBn2. The ESP threshold screens failed fits; parameter quality also
requires independent validation. Model, log, library and source hashes
connect all accepted outputs to the exact calculation.

These checks establish internal consistency and capped-model
compatibility. Independent peptides, multiple proteins, torsional
energetics and experimental comparisons remain necessary before a claim
of broad transferability.

## Progressive site ranking and steric relaxation

The default screened-Coulomb solver evaluates the current atomic charges in
a uniform solvent dielectric with Debye-Hückel screening. Its defaults are
298 K, dielectric 78.5 and 0.15 M monovalent salt. This approximation omits
the protein dielectric boundary and reaction field and runs entirely in Python.
APBS and Amber PBSA provide optional Poisson-Boltzmann calculations; APBS uses
the nonlinear equation with solute/solvent dielectric constants 2/78.5.
Solver identity and settings are recorded for every run, and an existing run
retains its recorded solver on resumption. The models can rank sites differently.

Every remaining carboxyl group is sampled on its own 1 Å lattice, built in axes
attached to the group (its carbon and two oxygens) and covering the union of 5 Å
spheres around the two oxygens. A point carries a weight between 0 and 1. The weight
falls smoothly over ±0.25 Å at the sphere edge and at the contact distance of every
atom (LJ half-Rmin plus the explicitly selected positive-probe radius). The score of a
group is

    score = −ln [ Σ w · exp(−φ) · h³ ]   (kBT; φ in kBT/e, h = lattice spacing in Å)

the Boltzmann-weighted accessible volume of a unit positive probe near the group.
The lowest score ranks first, so an open site with a favourable potential beats a
hindered one, and no single grid point decides. Because the lattice follows the
group, rotating or translating the protein does not change a score (the largest
change over 72 random rotations of nine proteins was 6 × 10⁻¹² kBT), and a
small coordinate change moves a score by a small amount. Sites whose scores agree
within 10⁻⁶ kBT, which happens only for symmetry copies, are ordered by residue
ordinal and group name, never by the text of an identifier. When no site is
accessible, the probe radius is first set to zero and then every atom radius to
0.25 Å, with a warning. The probe is a +1 charge; the rule has no fitted
parameters and has not been calibrated against measured site reactivity.

By default the whole order is planned first, on the structure as supplied, before
any minimization. At each planned step the chosen carboxyl group is replaced by its
template, the steric rotation search places the new side chain, and the next
ranking uses that unrelaxed structure. Protonation is the one supplied with the
input. The plan therefore depends on the input structure and the settings, and not
on the minimizer, the platform or the number of threads: a crystal structure can be
used directly. The chain of substitutions that follows applies the planned order and
minimizes after each step as before, so the saved structures are relaxed. The
plan is stored in `REFERENCE.json` and in `SITE_ORDER.csv`; `internal/plan/`
keeps the ranking of every planned step.

`--relaxed-ranking` ranks each step on the minimized structure instead, so the
choice follows the relaxation. The order is then a function of coordinates that
repeat bit for bit only on the CPU platform with one thread (and on the Reference
platform). Any other platform finds slightly different minima on every launch, and
two sites with nearly equal scores can swap. Save `SITE_ORDER.csv` and pass it to
`--site-order` to replay it on any machine or platform.

New hydrogens and missing heavy atoms are placed with a fixed random seed on the
OpenMM Reference platform, so preparation and the initial structure repeat
between runs. Minimization on one CPU thread repeats on the same machine.

Substitution preserves the remaining protein graph, peptide bonds,
disulfides and inherited coordinates. Deterministic bond rotations address
steric overlap while protecting backbone atoms, rings and disulfides.
Restrained OpenMM GBn2 minimization then relaxes the structure with ff14SB
and the custom RESP templates by default. Installed serial Amber and
ff19SB/ff99SBildn profiles are explicit alternatives. Each field is recomputed
from the updated state. This ranking is an electrostatic model for choosing sites, not a
prediction of chemical reaction rates.

## Native protonation and full parameters

PROPKA checks protonation before cationization and after each substitution at
pH 7.4, using generic-amine and fixed +1 controls. Native changes require
consensus at least one pH unit
from the target and persistence over two chemical steps. Compatible changes
rebuild side-chain hydrogens, reassign charges/parameters, minimize again and
repeat the diagnostic. Introduced ammonium and native terminal states are held;
missing native contexts and modified-product states are reported explicitly.

Every structure export includes all charges, masses, bonded/LJ/1-4 and CMAP
parameters in numeric JSON/XML, a full-system OFF library, ordinary Amber
frcmod and a type mapping. See [FORCE_FIELDS.md](FORCE_FIELDS.md) for the
profile transfer, complete rebuild and engine compatibility checks.

## Software references

- [OpenMM force fields and implicit-solvent models](https://docs.openmm.org/latest/userguide/application/02_running_sims.html).
- [APBS documentation](https://apbs.readthedocs.io/en/latest/index.html) and
  [continuum-solvation background](https://apbs.readthedocs.io/en/latest/background.html).

Gaussian/RESP development is separate from the installed Python runtime.
The repository does not redistribute Gaussian or standard Amber library
files.
