# GenomeAlign Studio

GenomeAlign Studio is a scientific DNA local-alignment project. Its C++17
Smith–Waterman engine is connected to a Streamlit dashboard. The sequential
engine is implemented; OpenMP, MPI, and Hybrid are shown as unavailable and are
reserved for later project phases.

## Requirements

- Ubuntu or Ubuntu on WSL2
- GNU C++ compiler and Make
- Python 3 and `venv`

## Build and test in Ubuntu WSL2

Run the following from the repository root in the Ubuntu terminal:

```sh
sudo apt update
sudo apt install -y build-essential make python3 python3-venv
make clean
make
mkdir -p ~/.venvs
python3 -m venv ~/.venvs/genomealign
source ~/.venvs/genomealign/bin/activate
python -m pip install --upgrade pip
python -m pip install -r backend/requirements.txt
make test
```

`make test` runs the C++ known-answer tests, command-line JSON/resource-limit
tests, Python validation and visualization tests, and Streamlit integration
tests. Keep the environment active when running the dashboard or tests.

## Run the Streamlit dashboard

After building the C++ engine and activating the virtual environment:

```sh
streamlit run backend/app.py
```

Streamlit prints a local URL, normally `http://localhost:8501`. The executable
must exist at `build/genome_align`; the dashboard reports an actionable error
if it has not been built.

## Run the C++ engine directly

The command-line defaults are match `2`, mismatch `-1`, and gap `-2`:

```sh
build/genome_align --seq1 ACGT --seq2 AGT
build/genome_align --seq1 ACGT --seq2 AGT --match 2 --mismatch -1 --gap -1
```

The engine writes one JSON object to standard output. The normal response
includes the normalized sequences, scoring parameters, optimal local score,
aligned sequences, zero-based half-open coordinates, percentage identity, and
engine computation time in milliseconds. Errors go to standard error and
return a non-zero exit status. Use `build/genome_align --help` for CLI help.

To opt into exporting the actual C++ dynamic-programming score matrix and
traceback coordinates for a small input:

```sh
build/genome_align --seq1 ACGT --seq2 AGT --include-matrix
```

Without `--include-matrix`, the existing JSON schema is unchanged. Matrix
export is limited to 40,000 cells. Direct C++ execution also limits sequences
to 100,000 bases each and scoring matrices to 4,000,000 cells.

## Dashboard features and limits

- A responsive landing page and working navigation for Home, Reference Search,
  Pairwise Alignment, Dataset Library, Performance Lab, and About.
- Pairwise Alignment and the sequential Performance Lab are available.
  Reference Search and Dataset Library explain that genuine datasets and
  functional search are planned for Stage B; they do not display fabricated
  records or results.
- Manual sequence entry or one-record FASTA upload for each sequence.
- Bundled examples in `data/sample_reference.fasta` and
  `data/sample_query.fasta`, plus seeded synthetic DNA generation.
- Configurable match, mismatch, and gap scores.
- Sequential execution only; OpenMP, MPI, and Hybrid cannot be run yet.
- Alignment score, identity, runtime, alignment statistics, coordinates,
  nucleotide composition, GC content, and JSON/plain-text downloads.
- Optional interactive Plotly heatmap and traceback overlay using the matrix
  returned by the C++ engine. Python does not reimplement the alignment.
- Actual sequential timing history within the current Streamlit session;
  unavailable parallel measurements, speedups, and efficiencies are left blank.
- Educational anti-diagonal wavefront visualization, explicitly presented as
  a conceptual simulation rather than parallel execution.

The dashboard accepts A, C, G, T, and N (case-insensitive); whitespace is
ignored. N is treated literally by the engine: N–N is a match and N against a
canonical base is a mismatch. GC content excludes N from its denominator.
Dashboard limits are 100,000 bases per sequence, 2,000,000 scoring-matrix
cells, 1,000,000 bytes per FASTA upload, and 30 seconds per engine run. Matrix
visualization is limited to 40,000 cells.

The approved implementation proceeds in four controlled stages. Stage A
(premium frontend and navigation) is complete. Stage B (genuine biological
datasets and sequential reference search) is next; OpenMP and comparative
benchmarks remain future work. See
[`docs/IMPLEMENTATION_STATUS.md`](docs/IMPLEMENTATION_STATUS.md) for verified
stage status and test results.

## Repository layout

- `src/`, `include/` — sequential C++ engine and public interface.
- `backend/` — Streamlit entry point, input validation, subprocess integration,
  Plotly visualizations, and styling.
- `tests/` — C++, CLI/JSON, Python helper, and Streamlit integration tests.
- `data/` — sample FASTA sequences.
- `docs/IMPLEMENTATION_STATUS.md` — current implementation, verified test
  results, known limits, and next phase.

Use `make clean` to remove generated C++ build files.
