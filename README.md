[![Codecov](https://codecov.io/github/chem-william/molio/coverage.svg?branch=main)](https://codecov.io/gh/chem-william/molio)
[![dependency status](https://deps.rs/repo/github/chem-william/molio/status.svg)](https://deps.rs/repo/github/chem-william/molio)
[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.19705648.svg)](https://doi.org/10.5281/zenodo.19705648)

# molio

`molio` is a Rust library for reading and writing chemistry files used in computational chemistry simulations. It provides a unified interface to access atomic (positions, velocities, atomic symbols) and trajectory (frames, topology) information and other data across various chemical file formats.

Currently supports

| Format              | Extension | Feature         |
| ------              | --------- | -------         |
| (Extended) XYZ      | .xyz      | `xyz` (default) |
| PDB                 | .pdb      | `pdb`           |
| SDF                 | .sdf      | `sdf`           |
| SMILES              | .smi      | `smi`           |
| AMBER Trajectories  | .nc       | `amber`         |
| AMBER Traj          | .ncrst    | `amber`         |
| TNG (read-only)     | .tng      | `tng`           |

Each format is behind a cargo feature, so you only compile the formats you need. Only `xyz` is enabled by default. For example, to add support for PDB and SDF files:

```sh
cargo add molio --features pdb,sdf
```

This project is heavily inspired by [`chemfiles`](https://github.com/chemfiles/chemfiles/), a modern C++ library with the same purpose.

## Usage

### Reading Trajectories

```rust
use std::path::Path;
use molio::Trajectory;

fn main() -> molio::Result<()> {
    // Open a trajectory file
    let path = Path::new("./src/tests-data/xyz/extended.xyz");
    let mut trajectory = Trajectory::open(path)?;

    // Read a specific frame (`None` if the index is out of bounds)
    let frame = trajectory.read_at(0)?.expect("the file has a first frame");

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
use molio::{Atom, Frame, Trajectory};

fn main() -> molio::Result<()> {
    // Create a trajectory file for writing
    let path = Path::new("output.xyz");
    let mut writer = Trajectory::create(path)?;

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

- AMBER: we use [netcdf3](https://docs.rs/netcdf3/latest/netcdf3/), a pure Rust implementation for reading and writing NetCDF-3 files, to read AMBER trajectories. However, due to the way that lib performs, writes to disk won't happen until we hit `finish()`. There are no partial writes.

This also means that we can only read AMBER trajectories based on NetCDF-3 files.

When reading the topology, we assume that the topology file has the name as the `.nc` file. For example, if the trajectory file is titled `trajectory.nc`, the topology must exist in `trajectory.parm7`. Otherwise, topology data won't be read.

- TNG: reading is supported through [tng-rs](https://docs.rs/tng-rs/latest/tng_rs/). Writing TNG files is not yet supported.

## Contributions
[Contributions](https://github.com/chem-william/molio/edit/main/CONTRIBUTING.md) are very welcome! Please open an [issue](https://github.com/chem-william/molio/issues/new) to discuss bugs or new features.

## Citation
Consider citing the original [`chemfiles`](https://github.com/chemfiles/chemfiles/) library.
