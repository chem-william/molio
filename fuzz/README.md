# Fuzzing

The targets named after a format feed arbitrary bytes to its reader, read the
frames, and compute the angles, dihedrals and impropers of each one. Readers
must return an error for malformed input, so a panic, a hang or an unbounded
allocation is a bug.

The `*_roundtrip` targets exist for the text formats. They write the frames
that were read to a second file in the same format, and read that file. The
writer may return an error, but a file it wrote must have the same frames, each
with as many atoms.

Fuzzing needs a nightly toolchain and [cargo-fuzz](https://github.com/rust-fuzz/cargo-fuzz):

```shell
cargo install cargo-fuzz
```

## Running a target

Run these from the repository root. The first directory is the corpus the
fuzzer writes to, the others are only read as seeds.

```shell
cargo +nightly fuzz run xyz fuzz/corpus/xyz src/tests-data/xyz -- -max_len=8192 -timeout=10
```

| Target          | Seeds                                      |
| --------------- | ------------------------------------------ |
| `xyz`           | `src/tests-data/xyz`                       |
| `pdb`           | `src/tests-data/pdb`                       |
| `sdf`           | `src/tests-data/sdf`                       |
| `smi`           | `src/tests-data/smi`                       |
| `amber`         | `fuzz/seeds/amber` `src/tests-data/netcdf` |
| `amber_restart` | `src/tests-data/netcdf`                    |
| `tng`           | `src/tests-data/tng`                       |
| `ase`           | `src/tests-data/ase`                       |

A round-trip target takes the seeds of its format, and the corpus of the reader
target is a good addition:

```shell
cargo +nightly fuzz run xyz_roundtrip fuzz/corpus/xyz_roundtrip fuzz/corpus/xyz src/tests-data/xyz -- -max_len=8192 -timeout=10
```

`-max_len` keeps the inputs small, which is what makes fuzzing fast. Larger
seeds are cut to that length. `fuzz/seeds/amber` holds small files written by
molio, as all the AMBER test files are larger than that.

The fuzzer stops at the first failure and saves the input in
`fuzz/artifacts/<target>/`. To keep going and collect all failures instead, add
`-fork=4 -ignore_crashes=1 -ignore_ooms=1 -ignore_timeouts=1`, and
`-max_total_time=<seconds>` to stop by itself.

The input is written to a temporary file for every run, as molio only reads
from paths. Point `TMPDIR` at a tmpfs if `/tmp` is on a disk.

## Reproducing a failure

```shell
cargo +nightly fuzz run xyz fuzz/artifacts/xyz/<file>
cargo +nightly fuzz tmin xyz fuzz/artifacts/xyz/<file>
```

`RUST_BACKTRACE=1` shows where a panic comes from.
