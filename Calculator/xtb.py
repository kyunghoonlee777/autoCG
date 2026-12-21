"""xTB single points, constrained relaxation and frequencies for autoCG."""

import shutil
import subprocess
from pathlib import Path
from tempfile import TemporaryDirectory

import numpy as np
from ase import Atoms
from ase.calculators.calculator import Calculator, all_changes
from ase.constraints import FixBondLengths
from ase.optimize import BFGS
from ase.units import Bohr, Hartree

from autoCG.utils import process


class XTB(Calculator):
    """Run a fresh xTB process per geometry. ASE uses eV, autoCG uses Hartree."""

    implemented_properties = ["energy", "forces"]
    content = None

    def __init__(self, command="xtb", working_directory=None, chg=0, multiplicity=1):
        super().__init__()
        executable = shutil.which(command)
        if executable is None:
            raise FileNotFoundError(f"Cannot find xTB executable: {command}")
        self.command = str(Path(executable).absolute())
        self.change_working_directory(working_directory or Path.cwd())
        self.chg = chg
        self.multiplicity = multiplicity

    def change_working_directory(self, working_directory):
        directory = Path(working_directory).resolve()
        directory.mkdir(parents=True, exist_ok=True)
        self.working_directory = str(directory)

    def _run(self, atoms, chg, multiplicity, task, output=None):
        if chg is None or multiplicity is None or multiplicity < 1:
            raise ValueError("xTB requires charge and positive spin multiplicity")
        if int(chg) != chg or int(multiplicity) != multiplicity:
            raise ValueError("Charge and spin multiplicity must be integers")

        with TemporaryDirectory(dir=self.working_directory) as scratch:
            xyz = Path(scratch) / "input.xyz"
            atoms.write(xyz, format="xyz")
            result = subprocess.run(
                [
                    self.command,
                    xyz.name,
                    task,
                    "--chrg",
                    str(int(chg)),
                    "--uhf",
                    str(int(multiplicity) - 1),
                ],
                cwd=scratch,
                stdout=subprocess.PIPE,
                stderr=subprocess.STDOUT,
                text=True,
            )
            if result.returncode:
                raise RuntimeError(
                    f"xTB {task} failed (exit {result.returncode})\n"
                    f"{result.stdout[-1200:]}"
                )
            if task == "--hess":
                if output is not None:
                    for name in ("vibspectrum", "g98.out"):
                        source = Path(scratch) / name
                        if source.is_file():
                            shutil.copyfile(source, Path(output) / name)
                lines = (Path(scratch) / "vibspectrum").read_text().splitlines()
                # xTB writes mode index, optional symmetry label and frequency.
                modes = []
                for line in lines:
                    fields = line.split()
                    if fields and fields[0].isdigit():
                        modes.append(float(next(x for x in fields[1:] if "." in x)))
                if len(modes) != 3 * len(atoms) or not np.isfinite(modes).all():
                    raise ValueError("Incomplete xTB vibrational spectrum")
                return np.array(modes)

            for line in reversed(result.stdout.splitlines()):
                if "TOTAL ENERGY" in line:
                    energy = float(line.split("TOTAL ENERGY", 1)[1].split()[0])
                    if np.isfinite(energy):
                        break
            else:
                raise RuntimeError(f"Missing xTB energy\n{result.stdout[-1200:]}")
            if task == "--sp":
                return energy

            # Turbomole gradient block contains N positions followed by N gradients.
            lines = (Path(scratch) / "gradient").read_text().splitlines()
            start = next(i for i, line in enumerate(lines) if "cycle" in line)
            start += 1 + len(atoms)
            gradient = np.array(
                [
                    [float(x.replace("D", "E")) for x in line.split()]
                    for line in lines[start : start + len(atoms)]
                ]
            )
            if gradient.shape != (len(atoms), 3) or not np.isfinite(gradient).all():
                raise ValueError("Invalid xTB gradient")
            return energy, gradient

    def calculate(self, atoms=None, properties=("energy",), system_changes=all_changes):
        super().calculate(atoms, properties, system_changes)
        energy, gradient = self._run(self.atoms, self.chg, self.multiplicity, "--grad")
        self.results = {
            "energy": energy * Hartree,
            "forces": -gradient * Hartree / Bohr,
        }

    def get_frequencies(self, atoms, output=None):
        """Return xTB harmonic wavenumbers in cm^-1, with imaginary modes negative."""
        return self._run(atoms, self.chg, self.multiplicity, "--hess", output)

    def get_energy(self, molecule, chg=None, multiplicity=None):
        """Return the single-point energy in Hartree without changing the geometry."""
        atoms = Atoms(molecule.get_z_list(), positions=molecule.get_coordinate_list())
        if chg is None:
            chg = molecule.get_chg()
        if multiplicity is None:
            multiplicity = molecule.get_multiplicity()
        return self._run(atoms, chg, multiplicity, "--sp")

    def relax_geometry_steep(
        self,
        molecule,
        constraints,
        chg=None,
        multiplicity=None,
        file_name="test",
        num_relaxation=5,
        maximal_displacement=0.2,
    ):
        """Run bounded BFGS steps holding the current scan bond lengths fixed."""
        atoms = Atoms(molecule.get_z_list(), positions=molecule.get_coordinate_list())
        atoms.calc = XTB(
            self.command,
            self.working_directory,
            molecule.get_chg() if chg is None else chg,
            molecule.get_multiplicity() if multiplicity is None else multiplicity,
        )
        if constraints:
            atoms.set_constraint(FixBondLengths(list(constraints)))
        optimizer = BFGS(atoms, maxstep=maximal_displacement, logfile=None)
        optimizer.run(fmax=0.05, steps=num_relaxation)
        process.locate_molecule(molecule, atoms.positions)
        molecule.energy = atoms.get_potential_energy() / Hartree

    def clean_scratch(self):
        """Scratch files are already removed after each calculation."""
