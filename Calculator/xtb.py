"""Single-point xTB energies for UFF-generated geometries."""

import math
import shutil
import subprocess
from pathlib import Path
from tempfile import TemporaryDirectory


class XTB:
    def __init__(self, command="xtb", working_directory=None):
        executable = shutil.which(command)
        if executable is None:
            raise FileNotFoundError(f"Cannot find xTB executable: {command}")
        self.command = str(Path(executable).absolute())
        self.change_working_directory(working_directory or Path.cwd())

    def change_working_directory(self, working_directory):
        directory = Path(working_directory).resolve()
        directory.mkdir(parents=True, exist_ok=True)
        self.working_directory = str(directory)

    def get_energy(self, molecule, chg=None, multiplicity=None):
        """Return the single-point energy in Hartree without changing the geometry."""
        if chg is None:
            chg = molecule.get_chg()
        if multiplicity is None:
            multiplicity = molecule.get_multiplicity()
        if chg is None or multiplicity is None or multiplicity < 1:
            raise ValueError("xTB requires charge and positive spin multiplicity")

        with TemporaryDirectory(dir=self.working_directory) as scratch:
            xyz = Path(scratch) / "input.xyz"
            xyz.write_text(f"{len(molecule.atom_list)}\n\n{molecule.get_content()}\n")
            result = subprocess.run(
                [
                    self.command,
                    xyz.name,
                    "--sp",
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
        if not result.returncode:
            for line in reversed(result.stdout.splitlines()):
                if "TOTAL ENERGY" in line:
                    energy = float(line.split("TOTAL ENERGY", 1)[1].split()[0])
                    if math.isfinite(energy):
                        return energy
                    break
        raise RuntimeError(
            f"xTB single point failed (exit {result.returncode})\n"
            f"{result.stdout[-1200:]}"
        )

    def clean_scratch(self):
        """Scratch files are already removed after each single point."""
