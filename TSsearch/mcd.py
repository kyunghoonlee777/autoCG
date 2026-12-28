"""Gradient-driven bond scans adapted from acerxn2's MultiCoordinate Driving."""

import numpy as np
from ase.calculators.singlepoint import SinglePointCalculator
from ase.constraints import FixBondLengths
from ase.optimize import BFGS

from autoCG.TSsearch import save_path
from autoCG.utils import ic


class MCD:
    """Drive one changing distance per step and relax the unconstrained coordinates."""

    def __init__(self, calculator, num_relaxation=5, step_size=0.1):
        if num_relaxation < 1 or not np.isfinite(step_size) or step_size <= 0:
            raise ValueError("Use positive relaxation steps and bond step size")
        self.calculator = calculator
        self.num_relaxation = num_relaxation
        self.step_size = step_size

    def scan(self, reactant, product, bonds, output):
        """Use zero-based pairs and product distances as targets in angstroms.

        Return ASE snapshots and an unconstrained peak. Only the selected
        distances are driven to their product values.
        """
        if not np.array_equal(reactant.numbers, product.numbers):
            raise ValueError("R and P must have the same ordered element list")
        atoms = reactant.copy()
        atoms.calc = self.calculator
        pairs = [tuple(sorted(pair)) for pair in bonds]
        if not pairs or len(set(pairs)) != len(pairs):
            raise ValueError("Supply distinct changing bonds")
        for i, j in pairs:
            if not 0 <= i < j < len(atoms):
                raise ValueError(f"Invalid bond {(i, j)}")
        initial = np.array([atoms.get_distance(*pair) for pair in pairs])
        target = np.array([product.get_distance(*pair) for pair in pairs])
        if (
            not np.isfinite([initial, target]).all()
            or min(initial.min(), target.min()) <= 0
        ):
            raise ValueError("Bond lengths must be finite and positive")
        delta = target - initial
        counts = np.ceil(np.abs(delta) / self.step_size).astype(int)
        if counts.sum() < 2:
            raise ValueError("MCD needs at least two moves. Check pairs and step size.")
        completed = np.zeros_like(counts)
        trajectory = []

        while True:
            frame = atoms.copy()
            frame.set_constraint()
            frame.calc = SinglePointCalculator(
                frame, energy=atoms.get_potential_energy()
            )
            trajectory.append(frame)
            active = np.flatnonzero(completed < counts)
            if not active.size:
                break
            selected = active[0]
            if len(active) > 1:
                # Solve B.T @ dE/dq = dE/dx using unprojected Cartesian forces.
                # Fixed-bond forces would erase the signal used to rank the moves.
                matrix = ic.get_wilsonB_matrix(atoms.positions, pairs)
                gradient = -atoms.get_forces(apply_constraint=False).ravel()
                slopes = np.linalg.lstsq(matrix.T, gradient, rcond=None)[0]
                costs = slopes[active] * np.sign(delta[active])
                selected = active[np.argmin(costs)]

            completed[selected] += 1
            lengths = initial + delta * completed / np.maximum(counts, 1)
            # Project the whole set at once, including pairs sharing an atom.
            atoms.set_constraint(FixBondLengths(pairs, bondlengths=lengths))
            atoms.set_positions(atoms.get_positions())
            with BFGS(atoms, logfile=None) as optimizer:
                optimizer.run(fmax=0.05, steps=self.num_relaxation)
            actual = [atoms.get_distance(*pair) for pair in pairs]
            if not np.allclose(actual, lengths, rtol=0, atol=1e-6):
                raise RuntimeError("MCD relaxation lost a bond constraint")

        return save_path(trajectory, output)
