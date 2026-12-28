"""Fixed-end nudged elastic band adapted from acerxn's TSsearch/neb.py."""

from pathlib import Path

import numpy as np
from ase.build import minimize_rotation_and_translation
from ase.mep import NEB as ASEBand
from ase.optimize import FIRE

from autoCG.TSsearch import save_path


class NEB:
    """Optimize a fixed-end band using independent ASE calculators per image."""

    def __init__(self, calculator_factory, num_image=11, max_cycles=100, fmax=0.05):
        if num_image < 1 or max_cycles < 1 or not np.isfinite(fmax) or fmax <= 0:
            raise ValueError(
                "Use positive image count, cycle count and force tolerance"
            )
        self.calculator_factory = calculator_factory
        self.num_image = num_image
        self.max_cycles = max_cycles
        self.fmax = fmax

    def scan(self, reactant, product, output):
        """Return all ASE images, including both endpoints, and a peak guess."""
        if not np.array_equal(reactant.numbers, product.numbers):
            raise ValueError("R and P must have the same ordered element list")
        start, end = reactant.copy(), product.copy()
        minimize_rotation_and_translation(start, end)
        if np.allclose(start.positions, end.positions):
            raise ValueError("Identical endpoints after alignment")
        images = [start] + [start.copy() for _ in range(self.num_image)] + [end]
        band = ASEBand(images, method="improvedtangent", climb=False)
        band.interpolate(method="idpp")
        for image in images:
            image.calc = self.calculator_factory()

        output = Path(output)
        output.mkdir(parents=True, exist_ok=True)
        with FIRE(band, logfile=str(output / "neb.log")) as optimizer:
            converged = optimizer.run(fmax=self.fmax, steps=self.max_cycles)
        return save_path(images, output, converged)
