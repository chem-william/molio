"""Write the .traj files in this folder. Last run with ASE 3.29.0."""

from pathlib import Path

import numpy as np
from ase import Atoms
from ase.calculators.singlepoint import SinglePointCalculator
from ase.constraints import FixAtoms
from ase.data import atomic_masses, chemical_symbols
from ase.io.trajectory import Trajectory

HERE = Path(__file__).parent


def water():
    return Atoms(
        "OH2",
        positions=[[0.0, 0.0, 0.1], [0.0, 0.76, -0.48], [0.0, -0.76, -0.48]],
        cell=[[10.0, 0.0, 0.0], [1.0, 11.0, 0.0], [2.0, 3.0, 12.0]],
        pbc=[True, True, False],
    )


# Everything the reader knows about. The first frame has calculator results, the second has not.
with Trajectory(HERE / "water.traj", "w") as traj:
    atoms = water()
    atoms.set_masses([15.999, 2.014, 1.008])
    atoms.set_tags([0, 1, 2])
    atoms.set_initial_charges([-0.8, 0.4, 0.4])
    atoms.set_initial_magnetic_moments([1.0, 0.0, -1.0])
    atoms.set_momenta([[1.0, 2.0, 3.0], [0.1, 0.2, 0.3], [0.0, 0.0, -0.5]])
    atoms.set_constraint(FixAtoms([0]))
    atoms.info = {
        "name": "water",
        "step": 7,
        "converged": True,
        "field": np.array([0.1, 0.2, 0.3]),
        "rotation": np.arange(9.0).reshape(3, 3),
        "weights": [1, 2, 3, 4],
        "gap": float("nan"),
        "limits": [-float("inf"), float("inf")],
        "note": 'a "NaN" in a string',
        "nested": {"a": 1},
        "nothing": None,
    }
    atoms.calc = SinglePointCalculator(
        atoms,
        energy=-14.25,
        free_energy=-14.5,
        forces=np.arange(9.0).reshape(3, 3),
        stress=np.arange(6.0),
        dipole=np.array([0.0, 0.0, 0.4]),
        magmom=2.0,
        magmoms=np.array([1.5, 0.25, 0.25]),
        charges=np.array([-0.7, 0.35, 0.35]),
    )
    traj.write(atoms)
    atoms = atoms.copy()
    atoms.info = {}
    atoms.positions[0] = [0.5, 0.25, 0.125]
    traj.write(atoms)

# The atoms change, so every frame from the second on has its own header.
with Trajectory(HERE / "varying.traj", "w") as traj:
    atoms = Atoms("H", positions=[[1.0, 2.0, 3.0]])
    traj.write(atoms)
    atoms = Atoms("AuX", positions=[[0.0] * 3, [1.0] * 3], momenta=[[1.0] * 3, [0.0] * 3])
    traj.write(atoms)
    traj.write(Atoms())

# More than 42 frames, so the table of offsets is moved from the header to the middle of the file.
with Trajectory(HERE / "many.traj", "w") as traj:
    for i in range(45):
        traj.write(Atoms("He", positions=[[i, 0.0, 0.0]]))

with Trajectory(HERE / "no-frames.traj", "w"):
    pass

# The number of atoms is constant, but something else in the header changes in every frame from the
# third on. The first two share a header.
with Trajectory(HERE / "headers.traj", "w") as traj:
    original = Atoms("CO", positions=[[0.0] * 3, [0.0, 0.0, 1.2]])
    traj.write(original)
    traj.write(original)
    atoms = original.copy()
    atoms.numbers[0] = 7
    traj.write(atoms)
    atoms = original.copy()
    atoms.pbc = True
    traj.write(atoms)
    atoms = original.copy()
    atoms.set_masses([13.0, 18.0])
    traj.write(atoms)
    atoms = original.copy()
    atoms.set_constraint(FixAtoms([0]))
    traj.write(atoms)
    traj.write(original)

# Only some of the calculator results. The forces are a list, so they are stored as JSON. The last
# frame has the results that are not in water.traj.
with Trajectory(HERE / "results.traj", "w") as traj:
    traj.write(Atoms("H"), energy=-42.0)
    traj.write(Atoms("H"), forces=[[1, 2, 3]])
    traj.write(
        Atoms("H2"),
        energies=np.array([1.0, 2.0]),
        stresses=np.arange(12.0).reshape(2, 6),
        born_effective_charges=np.arange(18.0).reshape(2, 3, 3),
        dielectric_tensor=np.arange(9.0).reshape(3, 3),
        polarization=np.array([1.0, 2.0, 3.0]),
    )

# One atom of every element. The default masses are not written, so `info` has a copy of them.
with Trajectory(HERE / "elements.traj", "w") as traj:
    atoms = Atoms(numbers=range(len(chemical_symbols)))
    atoms.info = {"symbols": " ".join(chemical_symbols), "masses": atomic_masses.tolist()}
    traj.write(atoms)
