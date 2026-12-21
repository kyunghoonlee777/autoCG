"""Search for an xTB saddle point from an aligned autoCG R/P pair using Sella."""

import argparse
from io import StringIO
from pathlib import Path

import numpy as np
from ase.build import minimize_rotation_and_translation
from ase.constraints import FixBondLengths
from ase.io import read
from ase.optimize import BFGS
from sella import Sella

from autoCG.Calculator.xtb import XTB


def search_ts(
    reactant,
    product,
    output,
    bonds,
    chg=0,
    multiplicity=1,
    fmax=0.015,
    steps=100,
    command="xtb",
    working_directory=None,
):
    """Return an ASE saddle candidate and xTB wavenumbers in cm^-1.

    Supply mapped R/P XYZ paths and (i, j, distance) guesses for changing
    bonds, using zero-based indices and angstroms. The product provides the
    initial conformation. All distance constraints are released before Sella.
    """
    if steps < 1 or not np.isfinite(fmax) or fmax <= 0:
        raise ValueError("Use positive steps and fmax")
    # autoCG appends a blank line after the last XYZ atom.
    start, end = (
        read(StringIO(Path(path).read_text().strip() + "\n"), format="xyz")
        for path in (reactant, product)
    )
    if not np.array_equal(start.numbers, end.numbers):
        raise ValueError("R and P must have the same ordered element list")
    minimize_rotation_and_translation(start, end)
    candidate = end.copy()
    candidate.calc = XTB(command, working_directory, chg, multiplicity)
    targets = {}
    for i, j, distance in bonds:
        pair = tuple(sorted((i, j)))
        if not 0 <= pair[0] < pair[1] < len(start) or pair in targets:
            raise ValueError(f"Invalid or duplicate bond {pair}")
        lower, upper = sorted((start.get_distance(i, j), end.get_distance(i, j)))
        if not lower < distance < upper:
            raise ValueError(f"Bond {pair} must start between {lower} and {upper} Å")
        targets[pair] = distance
        candidate.set_distance(i, j, distance, fix=0.5)
    if not targets:
        raise ValueError("Specify at least one changing bond")

    output = Path(output)
    output.mkdir(parents=True, exist_ok=False)
    # Project coupled distances together when several bonds share an atom.
    candidate.set_constraint(
        FixBondLengths(list(targets), bondlengths=list(targets.values()))
    )
    candidate.set_positions(candidate.get_positions())
    with BFGS(candidate, logfile=str(output / "pre.log")) as opt:
        if not opt.run(fmax=0.05, steps=steps):
            raise RuntimeError("Constrained xTB relaxation did not converge")
    candidate.set_constraint()
    candidate.write(output / "guess.xyz", format="xyz")
    with Sella(candidate, order=1, logfile=str(output / "sella.log")) as opt:
        if not opt.run(fmax=fmax, steps=steps):
            raise RuntimeError("Sella did not converge")
    candidate.write(output / "candidate.xyz", format="xyz")
    frequencies = candidate.calc.get_frequencies(candidate, output)
    np.savetxt(output / "frequencies_cm-1.txt", frequencies)
    return candidate, frequencies


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("reactant")
    parser.add_argument("product")
    parser.add_argument("output")
    parser.add_argument(
        "--bond",
        action="append",
        required=True,
        metavar=("I", "J", "ANGSTROM"),
        nargs=3,
        help="Zero-based changing bond and initial distance. Repeat as needed.",
    )
    parser.add_argument("--chg", type=int, default=0)
    parser.add_argument("--multiplicity", type=int, default=1)
    parser.add_argument("--working-directory")
    args = parser.parse_args()
    bonds = [(int(i), int(j), float(d)) for i, j, d in args.bond]
    del args.bond
    candidate, frequencies = search_ts(**vars(args), bonds=bonds)
    imaginary = frequencies[frequencies < 0]
    print("Imaginary frequencies (cm^-1):", imaginary)
    if len(imaginary) != 1:
        raise SystemExit("Expected one imaginary mode. Inspect the candidate.")
    for i, j, _ in bonds:
        print(f"Bond {i}-{j}: {candidate.get_distance(i, j):.4f} Å")
    print("Check the imaginary mode against the intended bond changes.")
