"""Reaction paths for atom-mapped ASE endpoints in autoCG."""

from pathlib import Path

import numpy as np
from ase.io import write
from ase.units import kcal, mol
from scipy.signal import find_peaks


def save_path(trajectory, output, converged=True):
    """Save a path and return its highest interior peak as an unrestrained guess."""
    energies = np.array([image.get_potential_energy() for image in trajectory])
    if not np.isfinite(energies).all():
        raise ValueError("Non-finite path energies")
    output = Path(output)
    output.mkdir(parents=True, exist_ok=True)
    write(output / "path.xyz", trajectory, format="xyz")
    profile = np.column_stack(
        (np.arange(len(energies)), energies, (energies - energies[0]) / (kcal / mol))
    )
    np.savetxt(
        output / "profile.log",
        profile,
        header="image energy_eV relative_kcal_per_mol",
        fmt=["%d", "%.10f", "%.6f"],
    )
    if not converged:
        raise RuntimeError("NEB did not converge. Saved the last band for inspection.")
    peaks, _ = find_peaks(energies)
    if not peaks.size:
        raise RuntimeError("No interior energy peak. Inspect path.xyz and profile.log.")
    index = peaks[np.argmax(energies[peaks])]
    guess = trajectory[index].copy()
    guess.set_constraint()
    guess.write(output / "guess.xyz", format="xyz")
    return trajectory, guess
