# Distributed-Genomic-Sequence-Alignment

GenomeAlign is a DNA local-alignment project. Phase 1 implements the
sequential Smith-Waterman algorithm in C++17. MPI, OpenMP, hybrid computing,
and the Streamlit interface are not part of this phase.

## Requirements

- A C++17 compiler (for example, `g++`)
- GNU Make
- Python 3 (used by the CLI JSON integration test)

## Compile

From the repository root, run:

```sh
make
```

The executable is created at `build/genome_align`.

## Run an alignment

Both DNA sequences are required. Scoring options are optional; their defaults
are match `2`, mismatch `-1`, and gap `-2`.

```sh
build/genome_align --seq1 ACGT --seq2 AGT
build/genome_align --seq1 ACGT --seq2 AGT --match 2 --mismatch -1 --gap -1
```

The DNA alphabet is `A`, `C`, `G`, `T`, and `N`, in either uppercase or
lowercase. The program writes a JSON object to standard output containing the
normalized input sequences, scoring parameters, optimal local score, aligned
sequences, zero-based half-open sequence coordinates, percentage identity,
and computation time in milliseconds. Errors are written to standard error
and return a non-zero exit status. Use `build/genome_align --help` to see the
command syntax.

For example, the second command above reports an alignment score of `5` and
the aligned sequences `ACGT` and `A-GT`.

## Test

Run the C++ known-answer tests and the CLI/JSON checks with:

```sh
make test
```

The tests cover an exact match, a local matching region, a gapped alignment,
sequences with no positive local match, input validation, and JSON output.
Run `make clean` to remove generated build files.
