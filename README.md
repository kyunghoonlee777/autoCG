# AutoCG

AutoCG generates aligned reactant and product (R/P) structures for transition
state (TS) searches. Given a reactant geometry and a set of bond changes,
AutoCG builds a common starting geometry and uses it to orient the two
endpoints. This is particularly useful for reactions involving several
molecules, where the relative orientation of the fragments affects the search.

If you use AutoCG in your research, please [cite the paper](#citation)
describing its reaction graph approach to generating R/P structures.

The aligned structures can be used as input to another program or passed
directly to AutoCG's [TS search](#transition-state-search). AutoCG can
prepare a TS guess from selected bond distances or from an energy profile
computed with multi-coordinate driving (MCD) or the nudged elastic band
(NEB) method. Sella then refines the guess using xTB energies and gradients.

## Requirements and setup

The core Python dependencies are NumPy, SciPy (≥ 1.11), RDKit and cclib.
The original generator imports cclib even when a different calculator is
selected. The examples below use Python 3.11.

| Workflow | Additional requirements |
| --- | --- |
| Staged R/P generation through `generate.py` | ORCA or Gaussian |
| R/P generation with xTB through the Python API | ASE and the `xtb` executable |
| MCD or NEB path search | ASE and xTB. NEB requires `ase.mep` |
| Saddle-point refinement and frequency analysis | ASE, xTB and Sella |
| Optional conformer sampling | [CREST](https://github.com/crest-lab/crest) |

Run the following command from the root of the cloned `autoCG` directory.
It adds the parent directory to Python's module search path so that
`import autoCG` works from other working directories.

```bash
export PYTHONPATH="$(dirname "$PWD")${PYTHONPATH:+:$PYTHONPATH}"
```

The executable for the selected calculator must be on `PATH`. For example,
`command -v xtb` should print the path to the xTB executable before running
the Diels–Alder example below.

## Generating aligned R/P structures

AutoCG provides two generators with the same `GuessGenerator` interface.

- **Staged relaxation** (`generate.py`) gradually adjusts the changing bond
  lengths and relaxes the remaining coordinates with the selected calculator.
  This approach is useful when the endpoints need additional relaxation
  before a path search.
- **Restrained UFF** (`generate_uff.py`) uses distance and position restraints
  to preserve fragment orientation during force-field minimization. It uses
  xTB single-point calculations to evaluate the resulting structures. This
  reduces the cost of preparing guesses, although the endpoints may still
  require optimization at the level of theory used for the path search.

### Example with reaction SMILES and xTB

In the Diels–Alder reaction of 1,3-butadiene with ethene, two C–C bonds
form to produce cyclohexene. The example specifies these pairs explicitly
in `reaction_info`. The keys `f` and `b` list forming and breaking bonds,
respectively. Both lists use **zero-based atom indices**.

```python
from autoCG import chem
from autoCG.Calculator.xtb import XTB
from autoCG.generate_uff import GuessGenerator

generator = GuessGenerator(calculator=XTB())
pairs, changes, mapping, matches = generator.get_oriented_RPs(
    chem.Intermediate("C=CC=C.C=[CH2]"),
    chem.Intermediate("C1C=CCCC1"),
    reaction_info={"f": [(0, 5), (3, 4)], "b": []},
    chg=0,
    multiplicity=1,
    save_directory="guesses",
)
if not matches or not all(matches[0]):
    raise RuntimeError("Check the first R/P pair before starting the TS search")
```

The first pair is written to `guesses/1/R.xyz` and `guesses/1/P.xyz`.
The connectivity check compares the generated structures with the expected
reactant and product. To use staged relaxation with xTB, change the import
to `from autoCG.generate import GuessGenerator` and choose a new output
directory.

When several atom mappings are possible, different mappings can imply
different bonds forming or breaking. Explicit pairs specify which
transformation to model, including the identity of any transferred hydrogen.

![Alternative bond changes for the same reactants and products](figures/multi.png)

The original `generate.py` command line also accepts reaction SMILES such
as `[H][H].[C-]#[O+]>>C=O`. Its current SMILES path can access the bond
changes before they have been inferred. For reproducible input, use explicit
pairs as above or the coordinate format below. The
[bond-change mapping algorithm](https://pubs.acs.org/doi/full/10.1021/ci3002217)
describes how a mapping can be inferred.

### Example with Cartesian coordinates and ORCA or Gaussian

The coordinate input file begins with the total charge and spin
multiplicity, followed by the reactant geometry in Å. A blank line separates
the geometry from the bond changes. In this format, atom indices are
**one-based**. Each pair is followed by `B` for bond breaking or `F` for
bond formation.

The following `input.com` describes H₂ and CO forming formaldehyde.
The H–H bond breaks and two C–H bonds form.

```text
0 1
H  0.35400009037695684  0.0  0.0
H -0.35400009037695684  0.0  0.0
C  0.5640604828962581   0.0  4.0
O -0.5640604828962581   0.0  4.0

1 2 B
1 3 F
2 3 F
```

The fragments can start in different orientations as long as their
coordinates reproduce the intended reactant connectivity.

![Initial geometry of hydrogen and carbon monoxide](figures/R.png)

Run the command from the directory containing `input.com`. The default
calculator is ORCA. Use `--calculator gaussian` for Gaussian.

```bash
python -m autoCG.generate "$PWD/input.com" --calculator orca \
    -sd "$PWD/guesses" -wd "$PWD/scratch"
```

### Output files

Each numbered directory contains one R/P pair. The parent directory
contains `guess.log`, which records the generation settings and results.

| File | Contents |
| --- | --- |
| `initial_ts.xyz` | Common starting geometry used to generate the endpoints |
| `R.xyz`, `P.xyz` | Aligned reactant and product structures |
| `TS_to_R.xyz`, `TS_to_P.xyz` | Constrained scan trajectories from the staged generator |
| `UFF_R.xyz`, `UFF_P.xyz` | Optional UFF preoptimization trajectories from the staged generator |
| `opt_R.xyz`, `opt_P.xyz` | Final relaxation trajectories from the staged generator |

## Transition state search

The direct and NEB examples use the Diels–Alder reaction above. The MCD
example follows H₂ + CO → H₂CO. In each case, the two XYZ files must
have the same atom order. Use **zero-based indices in the output
XYZ files** because removing spectator molecules can change the numbering.
Each command creates a new output directory. The default charge is 0 and
the default spin multiplicity is 1. Set `--chg` and `--multiplicity` for
other electronic states.

| Method | When to use it | Required input beyond the R/P pair |
| --- | --- | --- |
| Direct guess | Approximate TS bond lengths are available | Atom pairs and trial distances |
| MCD | The changing bonds are known but their TS lengths are uncertain | Atom pairs |
| NEB (experimental) | Both endpoints are relaxed and the full path is of interest | No prescribed bond changes |

### Direct guess from bond distances

The product is aligned to the reactant and relaxed with xTB while the
specified distances are held fixed. Each trial distance must lie between
its reactant and product values. For this example, both forming C–C bonds
start at 2.25 Å. The constraints are released before saddle-point refinement.

```bash
python -m autoCG.search_ts guesses/1/R.xyz guesses/1/P.xyz ts_direct \
    --bond 0 5 2.25 --bond 3 4 2.25
```

### Multi-coordinate driving (MCD)

MCD starts from the reactant and drives the specified distances toward
their product values. At each step, the projected energy gradient selects
the bond with the lowest directional energy slope. By default, AutoCG advances that
bond by up to 0.1 Å and holds all selected distances fixed while relaxing
the remaining coordinates for up to five BFGS steps. The options
`--step-size` and `--num-relaxation` control these limits.

#### Formaldehyde formation (H₂ + CO → H₂CO)

The animation follows the formation of formaldehyde. The marker tracks the
energy of each structure relative to the first image. At step 65, one C–H
distance has reached 1.10 Å while the other is still 1.70 Å. The H–H
distance increases sharply in the next step as the second C–H bond forms.

![MCD scan of H₂ and CO forming formaldehyde, showing the molecular geometry, three interatomic distances and relative energy at each step](figures/h2-co-mcd.gif)

The [reactant](examples/h2-co/R.xyz) contains separately optimized H₂ and CO
fragments. The [product](examples/h2-co/P.xyz) is optimized formaldehyde.
Both files list the atoms in H, H, C, O order. The two C–H distances are
driven toward their product values, leaving H–H free to relax. To reproduce
the scan, run the following command from the repository root.

```bash
python -m autoCG.search_ts examples/h2-co/R.xyz examples/h2-co/P.xyz ts_mcd \
    --method mcd --pair 0 2 --pair 1 2 --step-size 0.06 --num-relaxation 25
```

With xTB 6.2.3, the [energy profile](examples/h2-co/profile.log) peaked at
**+28.90 kcal/mol** at step 65 of the [MCD trajectory](examples/h2-co/path.xyz).
This value describes the constrained scan. Sella refined that image to a
[saddle point](examples/h2-co/candidate.xyz) with one imaginary frequency
of **1370i cm⁻¹**. Separate optimizations after displacement along that mode
in opposite directions recovered H₂ + CO and H₂CO. These endpoint checks
were performed separately from the command above.

### Nudged elastic band (NEB, experimental)

NEB optimizes a series of intermediate structures between two fixed
endpoints. Because the endpoints remain fixed, relax both structures
at the intended level of theory before starting the calculation. The
example assumes that these structures are available in `relaxed/` with
their original atom ordering preserved.

```bash
python -m autoCG.search_ts relaxed/R.xyz relaxed/P.xyz ts_neb \
    --method neb --num-image 11 --max-cycles 100
```

AutoCG aligns the endpoints, initializes the interior images by
image-dependent pair potential (IDPP) interpolation and optimizes the
band with FIRE. The default force tolerance is 0.05 eV/Å. The image
count excludes the two endpoints. If the band fails to converge, AutoCG
saves the last path for inspection and stops before refinement.

In the Diels–Alder example, the unrelaxed UFF endpoints produced a path
without an interior energy maximum. A separate run with relaxed endpoints
converged to a saddle that did not recover the intended reactant. Check
the path and the final mode before interpreting the result.

### Interpreting the results

For MCD and NEB, `path.xyz` contains the sequence of structures and
`profile.log` reports energies in eV and relative energies in kcal/mol
with respect to the first image. The highest interior local maximum
provides `guess.xyz`. If there is no interior peak, the search stops.
Add `--scan-only` to either command to inspect the path before refinement.

By default, Sella refines the guess to a first-order saddle point using
xTB gradients and a force tolerance of 0.015 eV/Å. The resulting geometry
is saved as `candidate.xyz`. The command reports a failure if the search
does not converge or the xTB spectrum in `frequencies_cm-1.txt` does not
contain exactly one imaginary frequency.

**One imaginary frequency alone does not identify the reaction.** Inspect
the displacement vectors in `g98.out` to see which bonds change. For the
direct Diels–Alder example, both forming bonds moved together in a mode
near 393i cm⁻¹. Separate optimizations after displacement in opposite
directions recovered the expected R/P connectivity. A full intrinsic
reaction coordinate (IRC) calculation can establish which minima the
saddle connects. AutoCG does not run an IRC automatically.

## Staged generator options

The following options apply to `generate.py`. Run
`python -m autoCG.generate input.com --help` for the full argument list.

| Option | Effect |
| --- | --- |
| `--save_directory` (`-sd`) | Destination for generated structures |
| `--working_directory` (`-wd`) | Scratch directory for calculator files |
| `--num_conformer` (`-nc`) | Maximum number of conformers to retain |
| `--scan_num_relaxation` (`-snr`) | Relaxation steps per constrained scan step |
| `--num_relaxation` (`-nr`) | Relaxation steps per endpoint optimization cycle |
| `--ts_scale` (`-ts`) | Multiplier on the sum of atomic radii for changing bonds in the starting geometry |
| `--form_scale` (`-fs`), `--break_scale` (`-bs`) | Distance scale factors for forming and breaking bonds |
| `--step_size` (`-s`) | Distance increment during the constrained scan |
| `--scan_qc_step_size` (`-sqc`), `--qc_step_size` (`-qc`) | Displacement limits during the scan and endpoint relaxation |
| `--energy_criteria` (`-ec`) | Energy change threshold for ending relaxation, in kcal/mol |
| `--preoptimize` (`-p`) | Enable UFF preoptimization before relaxation |
| `--stereo_enumerate` (`-se`) | Enumerate stereoisomers |
| `--use_crest` (`-uc`) | Sample conformers with CREST |
| `--check_connectivity` (`-cc`) | Filter pairs by connectivity |
| `--check_stereo` (`-cs`) | Compare stereochemistry with the input geometry |
| `--window` (`-w`) | Energy window in kcal/mol for grouping similar conformers |

## Extending AutoCG

The [calculator implementation guide](subpage/details.md) describes how
to interface the staged generator with another quantum chemistry program.

## Citation

Lee, K.; Lee, J.; Park, S.; Kim, W. Y.
[Facilitating Transition State Search with Minimal Conformational Sampling Using Reaction Graph](https://doi.org/10.1021/acs.jctc.4c01692).
*J. Chem. Theory Comput.* **2025**, *21* (5), 2487–2500.

```bibtex
@article{Lee2025AutoCG,
  author  = {Lee, Kyunghoon and Lee, Jinwon and Park, Shinyoung and Kim, Woo Youn},
  title   = {Facilitating Transition State Search with Minimal Conformational
             Sampling Using Reaction Graph},
  journal = {Journal of Chemical Theory and Computation},
  year    = {2025},
  volume  = {21},
  number  = {5},
  pages   = {2487--2500},
  doi     = {10.1021/acs.jctc.4c01692}
}
```

## License and contact

AutoCG is distributed under the [BSD 3-Clause License](LICENSE).
For questions, contact [Kyunghoon Lee](mailto:kyunghoonlee@kaist.ac.kr).
