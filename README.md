[![Codecov](https://codecov.io/github/chem-william/molio/coverage.svg?branch=main)](https://codecov.io/gh/chem-william/molio)
[![dependency status](https://deps.rs/repo/github/chem-william/molio/status.svg)](https://deps.rs/repo/github/chem-william/molio)
[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.19569838.svg)](https://doi.org/10.5281/zenodo.19569838)

# molio

`molio` is a Rust library for reading and writing the chemistry files used in computational chemistry simulations. It provides a framework to access atomic (positions, velocities, atomic symbols) and trajectory (frames, topology) information and other data across various chemical file formats.

Currently supports

| Format                                                       | Extension | Feature         |
| ------                                                       | --------- | -------         |
| (Extended) XYZ                                               | .xyz      | `xyz` (default) |
| PDB (Protein Data Bank)                                      | .pdb      | `pdb`           |
| SDF (MDL molfile, V2000)                                     | .sdf      | `sdf`           |
| SMILES                                                       | .smi      | `smi`           |
| AMBER NetCDF trajectories                                    | .nc       | `amber`         |
| AMBER NetCDF restart (read-only)                             | .ncrst    | `amber`         |
| TNG, GROMACS trajectories (read-only)                        | .tng      | `tng`           |
| ASE (Atomic Simulation Environment) trajectories (read-only) | .traj     | `ase`           |

Each format is behind a cargo feature, so you only compile the formats you need. Only `xyz` is enabled by default. For example, to add support for PDB and SDF files:

```sh
cargo add molio --features pdb,sdf
```

This project is heavily inspired by [`chemfiles`](https://github.com/chemfiles/chemfiles/), a modern C++ library with the same purpose.

## Usage

### Reading Trajectories

```rust
use std::path::Path;
use molio::TrajectoryReader;

fn main() -> molio::Result<()> {
    // Open a trajectory file
    let path = Path::new("./src/tests-data/xyz/extended.xyz");
    let mut trajectory = TrajectoryReader::open(path)?;

    // Read a specific frame (an error if the index is out of bounds)
    let frame = trajectory.read_at(0)?;

    // Access frame properties
    let energy = frame.properties["ENERGY"].expect_double();

    // Access atomic properties
    let atom = &frame[0];
    let unit_cell = frame.unit_cell();

    Ok(())
}
```

### Writing Trajectories

```rust
use std::path::Path;
use molio::{Atom, Frame, TrajectoryWriter};

fn main() -> molio::Result<()> {
    // Create a trajectory file for writing
    let path = Path::new("output.xyz");
    let mut writer = TrajectoryWriter::create(path)?;

    // Populate Frame with a single C atom with position [1.0, 2.0, 3.0]
    let mut frame = Frame::new();
    frame.add_atom(Atom::new("C"), [1.0, 2.0, 3.0]);
    // ..add other properties here

    // Write frames
    writer.write(&frame)?;

    // Optionally, explicitly finalize the file (for example, adds END record for PDB)
    // If not called explicitly, finalization happens when writer is dropped
    writer.finish()?;

    Ok(())
}
```

### Format specific notes

- Extended XYZ: a string value of a frame property is written in double quotes, or in single quotes if it contains a double quote. ASE and chemfiles both read such a line. There is no way to write a value with both kinds of quote that they both read, so writing a frame with such a value is an error. The name of an atom can not be quoted, so writing a frame with whitespace in one is an error too.

A frame property is not saved, with a warning, if its name contains both kinds of quote, or if its name or its string value contains a line break.

- SMILES: `@` and `@@` say whether the neighbors of an atom go counterclockwise or clockwise, seen from the first neighbor. A SMILES string lists the neighbors in the order they are written, but the `chirality` property lists them by atom index. An implicit hydrogen is sorted as if it had the index of the atom it belongs to.

  For atoms in rings, the two orders can differ. The property can then be `@@` where the file has `@`, but it describes the same molecule. The writer converts it back to match the SMILES it writes.

  Other tags, like `@SP1`, can not be converted. They are dropped with a warning if the two orders differ.

  Writing an atom to SMILES is an error if its symbol is not an element or `*`.

- AMBER: we use [netcdf3](https://docs.rs/netcdf3/latest/netcdf3/), a pure Rust implementation for reading and writing NetCDF-3 files, to read AMBER trajectories. However, due to the way that lib performs, writes to disk won't happen until we hit `finish()`. There are no partial writes.

This also means that we can only read AMBER trajectories based on NetCDF-3 files.

When reading the topology, we assume that the topology file has the name as the `.nc` file. For example, if the trajectory file is titled `trajectory.nc`, the topology must exist in `trajectory.parm7`. Otherwise, topology data won't be read.

- TNG: reading is supported through [tng-rs](https://docs.rs/tng-rs/latest/tng_rs/). Writing TNG files is not yet supported.

- ASE trajectories: reads `.traj` files of [ASE](https://ase-lib.org/), but not the old ones based on Python pickles. Writing is not yet supported.

Velocities are converted to Å/ps, and all other values keep the units of ASE (eV, Å and elementary charges). Calculator results are stored as properties with the same names as in ASE: for example `energy` and `stress` in the frame, and `forces` in the atoms. The entries of `atoms.info` are also frame properties, except for those that do not fit in a `Property`, such as nested dictionaries. Constraints and the calculator's name and parameters are not read.

As for the other formats, it is an error if a unit cell is left-handed, or if it is orthorhombic but not aligned with the axes.

## Contributions
[Contributions](https://github.com/chem-william/molio/blob/main/CONTRIBUTING.md) are very welcome! Please open an [issue](https://github.com/chem-william/molio/issues/new) to discuss bugs or new features.

## Citation
Consider citing the original [`chemfiles`](https://github.com/chemfiles/chemfiles/) library.
