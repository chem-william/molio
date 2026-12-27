"""Write `ase-<version>.traj` in this folder, with an old version of ASE.

Run with ASE 3.10.0 and 3.18.1, using Python 3.8 and numpy 1.19.5. Files from ASE 3.10.0 start with
`AFFormat` instead of `- of Ulm`.
"""

import os

import numpy as np
from ase import Atoms
from ase.calculators.singlepoint import SinglePointCalculator
from ase.io.trajectory import Trajectory

try:
    from ase import __version__ as version
except ImportError:
    from ase.version import version

atoms = Atoms(
    "HLi",
    positions=[[0, 0, 0], [0, 0, 1.5]],
    cell=[[4, 0, 0], [1, 5, 0], [0, 1, 6]],
    pbc=True,
)
atoms.set_momenta([[1, 0, 0], [0, 2, 0]])
atoms.set_calculator(
    SinglePointCalculator(atoms, energy=-1.5, forces=np.arange(6.0).reshape(2, 3))
)

here = os.path.dirname(os.path.abspath(__file__))
traj = Trajectory(os.path.join(here, "ase-{}.traj".format(version)), "w")
traj.write(atoms)
traj.close()
