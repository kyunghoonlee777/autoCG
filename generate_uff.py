"""Generate oriented reactant/product guesses with restrained UFF and xTB.

Use GuessGenerator.get_oriented_RPs with zero-based forming and breaking bonds.
Endpoint energies are single points in Hartree, not optimized xTB minima.
"""

from pathlib import Path

import numpy as np
from rdkit.Chem.rdForceFieldHelpers import UFFGetMoleculeForceField

from autoCG import generate
from autoCG.Calculator import rdFF, xtb
from autoCG.utils import process


class GuessGenerator(generate.GuessGenerator):
    def __init__(self, calculator=None, **options):
        if calculator is None:
            calculator = xtb.XTB()
        super().__init__(calculator=calculator, **options)

    def get_oriented_RPs(
        self,
        reactant,
        product,
        reaction_info=None,
        chg=None,
        multiplicity=None,
        save_directory=None,
        working_directory=None,
    ):
        # The shared workflow inspects breaking bonds before its mapping step.
        if reaction_info is None:
            reaction_info = self.get_reaction_info(reactant, product)
        if not reaction_info:
            raise ValueError("Provide forming and breaking bonds or a mapped reaction")
        bonds = {key: list(reaction_info[key]) for key in ("f", "b")}
        return super().get_oriented_RPs(
            reactant,
            product,
            bonds,
            chg,
            multiplicity,
            save_directory,
            working_directory or save_directory or self.calculator.working_directory,
        )

    def adjust_to_ts(self, molecule, reaction_info, original_z_list):
        """Restore the real elements and scale bonds before separating endpoints."""
        for atom, number in zip(molecule.atom_list, original_z_list):
            atom.set_atomic_number(int(number))
        changing = {tuple(sorted(b)) for b in reaction_info["b"] + reaction_info["f"]}
        constraints = {}
        for i, j in molecule.get_bond_list(False):
            scale = self.ts_scale if (i, j) in changing else self.form_scale
            radius = (
                molecule.atom_list[i].get_radius() + molecule.atom_list[j].get_radius()
            )
            constraints[i, j] = scale * radius
        self.scale_bonds(molecule, constraints)
        molecule.energy = None

    def move_to_minima(self, molecule, broken_bonds, bond_k=100, atom_k=50):
        """Restrain dissociating bonds and preserve fragment orientation."""
        rd_mol = rdFF.get_rd_mol3D(molecule)
        force_field = UFFGetMoleculeForceField(rd_mol)
        if force_field is None:
            raise ValueError("Could not construct a UFF force field")
        atoms = molecule.atom_list
        for i, j in broken_bonds:
            distance = self.break_scale * (
                atoms[i].get_radius() + atoms[j].get_radius()
            )
            target = min(distance, self.max_separation)
            force_field.UFFAddDistanceConstraint(i, j, False, target, target, bond_k)
        for index in range(len(atoms)):
            force_field.UFFAddPositionConstraint(index, 0.0, atom_k)
        force_field.Initialize()
        if force_field.Minimize(maxIts=1000) != 0:
            raise RuntimeError("Restrained UFF minimization did not converge")
        positions = rd_mol.GetConformer().GetPositions()
        if not np.isfinite(positions).all() or not process.check_geometry(
            positions, 0.6
        ):
            raise ValueError("Invalid or overlapping atoms after UFF minimization")
        process.locate_molecule(molecule, positions)
        molecule.energy = None

    def generate_RP_pair(
        self,
        ts_molecule,
        reaction_info=None,
        chg=None,
        multiplicity=None,
        save_directory=None,
        working_directory=None,
    ):
        """Remove forming bonds for R and breaking bonds for P from the union graph."""
        if reaction_info is None:
            raise ValueError("Reaction bond changes are required")
        previous = self.save_directory
        if save_directory is not None:
            Path(save_directory).mkdir(parents=True, exist_ok=True)
        self.save_directory = save_directory
        try:
            self.write_geometry(ts_molecule, "initial_ts")
            endpoints = []
            for name, key in (("R", "f"), ("P", "b")):
                molecule = ts_molecule.copy()
                if chg is not None:
                    molecule.chg = chg
                molecule.multiplicity = multiplicity
                adjacency = molecule.get_adj_matrix().copy()
                for i, j in reaction_info[key]:
                    adjacency[i, j] = adjacency[j, i] = 0
                molecule.set_adj_matrix(adjacency)
                charges, orders = process.get_chg_list_and_bo_matrix_from_adj_matrix(
                    molecule, molecule.get_chg()
                )
                molecule.set_bo_matrix(orders)
                molecule.atom_feature["chg"] = charges
                self.move_to_minima(molecule, reaction_info[key])
                molecule.energy = self.calculator.get_energy(molecule)
                self.write_geometry(molecule, name)
                self.write_geometry(molecule, name, "com")
                endpoints.append(molecule)
            return tuple(endpoints)
        finally:
            self.save_directory = previous
