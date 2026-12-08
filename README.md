# Distributed-Genomic-Sequence-Alignment

GenomeAlign is a DNA local-alignment project. The C++17 sequential
Smith-Waterman engine is integrated with a Streamlit dashboard. OpenMP, MPI,
and hybrid execution modes are reserved for later phases.

## Requirements

- A C++17 compiler (for example, `g++`)
- GNU Make
- Python 3 and `venv`

## Compile

From the repository root, run:

```sh
make
```

The executable is created at `build/genome_align`.

## Run the dashboard in Ubuntu WSL2

Run these commands from the repository root inside Ubuntu WSL2:

```sh
sudo apt update
sudo apt install -y build-essential make python3 python3-venv
make
mkdir -p ~/.venvs
python3 -m venv ~/.venvs/genomealign
source ~/.venvs/genomealign/bin/activate
python -m pip install -r backend/requirements.txt
streamlit run backend/app.py
```

Streamlit opens the dashboard in a browser. Keep the virtual environment
active while running the dashboard. The C++ program must be built first; the
dashboard reports a clear error if `build/genome_align` is missing.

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

## Dashboard behavior

The dashboard accepts manual sequences or one-record FASTA uploads, lets you
configure the scoring parameters, and runs the existing C++ executable with
safe subprocess arguments. It displays the alignment, score, identity,
computation time, and offers a JSON download. Only Sequential is enabled;
OpenMP, MPI, and Hybrid are visibly unavailable until implemented.

The current C++ JSON does not include the scoring matrix, so a genuine matrix
heatmap cannot yet be rendered. The dashboard does not recreate the algorithm
in Python. Its performance section reports the real runtime for the current
sequential run and marks parallel measurements as unavailable.

## Test

Run the C++ known-answer tests, CLI/JSON checks, and frontend-to-engine tests
with:

```sh
make test
```

Run this command with the dashboard virtual environment activated so the
Streamlit integration tests can import the frontend.

The tests cover an exact match, a local matching region, a gapped alignment,
sequences with no positive local match, input validation, and JSON output.
Run `make clean` to remove generated build files.
