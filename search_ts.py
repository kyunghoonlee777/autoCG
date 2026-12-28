"""Search for an xTB saddle point from an aligned autoCG R/P pair using Sella."""

import argparse
from functools import partial
from io import StringIO
from pathlib import Path

import numpy as np
from ase.build import minimize_rotation_and_translation
from ase.constraints import FixBondLengths
from ase.io import read
from ase.optimize import BFGS

from autoCG.Calculator.xtb import XTB


def _distance_guess(start, end, bonds, calculator, output, steps):
    minimize_rotation_and_translation(start, end)
    candidate = end.copy()
    candidate.calc = calculator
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
    return candidate


def search_ts(
    reactant,
    product,
    output,
    bonds=(),
    chg=0,
    multiplicity=1,
    fmax=0.015,
    steps=100,
    command="xtb",
    working_directory=None,
    *,
    method="direct",
    pairs=(),
    step_size=0.1,
    num_relaxation=5,
    num_image=11,
    max_cycles=100,
    scan_only=False,
):
    """Return an ASE saddle candidate and xTB wavenumbers in cm^-1.

    Supply mapped R/P XYZ paths. Direct guesses use (i, j, distance) bonds.
    MCD uses (i, j) pairs and NEB uses all atoms. Indices start at zero.
    With scan_only, return the unrefined peak and None for the spectrum.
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
    if method not in ("direct", "mcd", "neb"):
        raise ValueError(f"Unknown search method: {method}")
    if (method != "direct" and bonds) or (method != "mcd" and pairs):
        raise ValueError("Use bonds only with direct guesses and pairs only with MCD")
    if method == "direct" and scan_only:
        raise ValueError("scan_only requires MCD or NEB")
    if method == "mcd" and not pairs:
        raise ValueError("Specify the changing atom pairs for MCD")
    if not scan_only:
        from sella import Sella

    output = Path(output)
    calculator = partial(XTB, command, working_directory, chg, multiplicity)
    if method == "direct":
        candidate = _distance_guess(start, end, bonds, calculator(), output, steps)
    else:
        output.mkdir(parents=True, exist_ok=False)
        if method == "mcd":
            from autoCG.TSsearch.mcd import MCD

            scanner = MCD(calculator(), num_relaxation, step_size)
            _, candidate = scanner.scan(start, end, pairs, output)
        else:
            from autoCG.TSsearch.neb import NEB

            scanner = NEB(calculator, num_image, max_cycles)
            _, candidate = scanner.scan(start, end, output)
        if scan_only:
            return candidate, None
        candidate.calc = calculator()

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
        default=[],
        metavar=("I", "J", "ANGSTROM"),
        nargs=3,
        help="Zero-based changing bond and initial distance. Repeat as needed.",
    )
    parser.add_argument("--method", choices=("direct", "mcd", "neb"), default="direct")
    parser.add_argument(
        "--pair",
        dest="pairs",
        action="append",
        nargs=2,
        type=int,
        default=[],
        metavar=("I", "J"),
        help="Zero-based MCD bond. Repeat for each changing bond.",
    )
    parser.add_argument("--step-size", type=float, default=0.1, help="MCD step in Å")
    parser.add_argument(
        "--num-relaxation", type=int, default=5, help="BFGS steps per MCD move"
    )
    parser.add_argument("--num-image", type=int, default=11, help="Interior NEB images")
    parser.add_argument(
        "--max-cycles", type=int, default=100, help="NEB optimizer steps"
    )
    parser.add_argument("--scan-only", action="store_true", help="Stop before Sella")
    parser.add_argument("--chg", type=int, default=0)
    parser.add_argument("--multiplicity", type=int, default=1)
    parser.add_argument("--working-directory")
    args = parser.parse_args()
    bonds = [(int(i), int(j), float(d)) for i, j, d in args.bond]
    del args.bond
    candidate, frequencies = search_ts(**vars(args), bonds=bonds)
    if frequencies is None:
        print("Path search complete. Inspect path.xyz, profile.log and guess.xyz.")
        raise SystemExit(0)
    imaginary = frequencies[frequencies < 0]
    print("Imaginary frequencies (cm^-1):", imaginary)
    if len(imaginary) != 1:
        raise SystemExit("Expected one imaginary mode. Inspect the candidate.")
    for i, j, _ in bonds:
        print(f"Bond {i}-{j}: {candidate.get_distance(i, j):.4f} Å")
    print("Check the imaginary mode against the intended bond changes.")
