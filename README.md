# GenomeAlign Studio

**Distributed Genomic Sequence Alignment Engine** is a Parallel and
Distributed Computing semester project. One exact local-alignment algorithm
(Smith–Waterman) is implemented four ways — **sequential, OpenMP, MPI and
hybrid MPI + OpenMP** — in C++17. It is applied to genuine NCBI reference
sequences and presented through a Streamlit web application.

- **Reference Search** ranks one DNA query against a local library of genuine
  NCBI records on both strands.
- **Pairwise Alignment** finds the optimal local alignment of two sequences,
  with the scoring matrix exported by the engine.
- **Performance Laboratory** runs identical workloads on every engine and
  reports measured runtime, speedup and efficiency.
- **Dataset Library** lets you browse records, import by accession, upload
  FASTA libraries and generate synthetic data.

All computation runs in our own C++ engines. No external alignment service
(such as BLAST) is used.

## Quick start (fresh clone, Ubuntu or WSL2)

Requirements: `g++` with OpenMP (C++17), GNU `make`, Open MPI (`mpic++`,
`mpirun`) and Python 3.11+. If `mpic++` is missing, the MPI/hybrid
executable and its tests are skipped automatically, and the app offers only
Sequential and OpenMP.

```sh
sudo apt update
sudo apt install -y build-essential make openmpi-bin libopenmpi-dev python3 python3-venv git

git clone https://github.com/Kashif441/Distributed-Genomic-Sequence-Alignment.git
cd Distributed-Genomic-Sequence-Alignment

python3 -m venv ~/venvs/genomealign
~/venvs/genomealign/bin/pip install -r requirements.txt

make                 # build/genome_align (serial+OpenMP), build/genome_align_mpi (MPI+hybrid)
make test            # C++ unit, CLI, MPI/hybrid, Python and Streamlit AppTest suites
~/venvs/genomealign/bin/streamlit run app/streamlit_app.py --server.address 127.0.0.1
```

Then open <http://127.0.0.1:8501>. On Windows with WSL2, use `127.0.0.1`
rather than `localhost`. The Makefile uses `~/venvs/genomealign/bin/python`
when it exists. With a different environment, run
`make test PYTHON=/path/to/python`.

The genuine NCBI library (`data/real/`), its metadata, the synthetic
benchmark sets and the recorded benchmark results are all committed. The app
therefore works offline straight after cloning. Importing new accessions
from NCBI needs internet access. You can optionally set the environment
variables `NCBI_EMAIL` and `NCBI_API_KEY`; never commit them.

Data commands (see [data/README.md](data/README.md)). Activate the environment first:

```sh
source ~/venvs/genomealign/bin/activate
python scripts/download_dataset.py            # genuine NCBI library (internet required)
python scripts/download_dataset.py --expand   # grow it to about 1,000 records
python scripts/generate_dataset.py --standard # reproducible synthetic benchmark sets
python scripts/benchmark.py                   # measured benchmark suite -> results/benchmarks/
```

## Command-line engines

```sh
# pairwise (default task, backward compatible with the original CLI)
build/genome_align --seq1 ACGTACGT --seq2 ACGTCGT --match 2 --mismatch -1 --gap -2
build/genome_align align --seq1-file a.fa --seq2-file b.fa --mode openmp --threads 8
build/genome_align --seq1 ACGT --seq2 AGT --export-matrix          # adds matrix + traceback path

# reference search (both strands by default)
build/genome_align search --query-file q.fa --library data/real/bacterial_16s.fasta --top 10 \
    --mode openmp --threads 8

# distributed
mpirun --use-hwthread-cpus --bind-to none -np 4 build/genome_align_mpi search \
    --query-file q.fa --library data/real/animal_coi.fasta --mode mpi
mpirun --use-hwthread-cpus --bind-to none -np 2 build/genome_align_mpi align \
    --seq1-file a.fa --seq2-file b.fa --mode hybrid --threads 4
```

Output is a JSON object. Pairwise output keeps every original field
(`sequence1`, `sequence2`, `scoring`, `score`, `aligned_sequence1/2`,
`start1/end1/start2/end2`, `identity_percent`, `computation_time_ms`) and
adds `alignment_length`, `matches`, `mismatches`, `gaps`,
`query_coverage_percent`, `reference_coverage_percent`, sequence lengths, an
`engine` block and, on request, `matrix`. Coordinates are zero-based and
half-open. Errors go to standard error with a non-zero exit status.

**Scoring rule.** Identical A/C/G/T score `+match`. A differing pair, or any
pair involving **N**, scores the mismatch penalty, so an unknown base is never
counted as a confirmed match. Identity is the share of aligned columns that
are identical unambiguous bases. Defaults are match 2, mismatch −1, gap −2.

## Architecture

```
Streamlit (app/)  ──>  Python orchestration (genomealign/)  ──>  C++ engines (build/)
 pages, CSS, Plotly     validation, datasets, NCBI client,        genome_align       serial | openmp
                        subprocess control, benchmarks            genome_align_mpi   mpi | hybrid
                                   │                                        │
                                   └────── data/ (FASTA + metadata.json) ───┘
```

All engines share one cell kernel (`include/sw_kernels.h`). The recurrence,
the traceback priority (diagonal > up > left) and the tie rule (highest
score, then smallest row, then smallest column) are therefore identical, and
every engine returns the same alignment. The test suite verifies this.

| | Pairwise alignment | Reference search |
|---|---|---|
| **Sequential** | full matrix + traceback | linear-memory score pass per (reference, strand); full traceback for reported hits |
| **OpenMP** | blocked **anti-diagonal wavefront**: tiles on one anti-diagonal run concurrently; an `omp for` barrier separates diagonals; per-tile maxima reduced in fixed order | comparisons distributed with `schedule(dynamic,1)`, largest first; each writes its own slot |
| **MPI** | **column-block distributed wavefront**: rank *r* receives rank *r−1*'s boundary column per row chunk, computes, and forwards its own; deterministic global max (`MPI_Allgather`); traceback handed leftwards across ranks | rank 0 broadcasts the query, assigns references with longest-processing-time balancing, sends each rank only its sequences, gathers with `MPI_Gatherv`, ranks and refines |
| **Hybrid** | MPI column blocks + OpenMP sub-tile wavefront inside each rank's row chunk | MPI distribution + OpenMP dynamic scheduling inside each rank; `MPI_THREAD_FUNNELED` |

**Safety limits** (enforced in C++ and pre-checked in Python):
- Pairwise: 100,000 bases per sequence and 36 M matrix cells.
- Matrix export: ≤ 40,000 cells (≤ 300 per side).
- Search: query ≤ 5,000 bases, reference ≤ 7,000 bases, total workload ≤ 2×10¹⁰ cells.
- Scores within ±100.
- Workers: `processes × threads ≤ CPUs` (oversubscription is refused).
- Uploads: ≤ 5 MB.

Every engine call has a time limit and process-group cleanup. Subprocesses
are always launched with argument lists, never a shell.

## Benchmark results

See [docs/IMPLEMENTATION_STATUS.md](docs/IMPLEMENTATION_STATUS.md#benchmarks)
for the measured tables, methodology and hardware notes. Raw CSVs are in
`results/benchmarks/`.

## Demonstration guide

See [docs/DEMO_GUIDE.md](docs/DEMO_GUIDE.md).

## Repository layout

| Path | Contents |
|---|---|
| `src/`, `include/` | C++17 engines: sequential, OpenMP, MPI, hybrid; shared kernel `sw_kernels.h` |
| `genomealign/` | Python orchestration: FASTA, NCBI client, datasets, engine wrapper, benchmarks |
| `app/` | Streamlit application (`streamlit_app.py`, `views/`, design system, charts, local fonts) |
| `data/` | Genuine NCBI FASTA + `metadata.json`, synthetic sets, known-answer fixtures |
| `scripts/` | Dataset download/generation and benchmark CLI |
| `results/benchmarks/` | Measured benchmark CSVs and hardware descriptions |
| `tests/` | C++ unit tests, CLI/MPI tests, Python and Streamlit tests |
| `docs/` | Implementation plan, implementation status (incl. benchmarks), demo guide |
| `backend/` | Earlier sequential-only Streamlit prototype, kept for history (superseded by `app/`) |

## Known limitations

- Benchmarks were measured on one laptop CPU (Intel i7-1355U: 2 performance
  cores and 8 efficiency cores, 15 W) under WSL2. Scaling is limited by the
  shared power budget and by uneven core speeds. Multi-machine MPI was not
  tested.
- Matrix export is unavailable for MPI and hybrid runs, because the matrix is
  partitioned across ranks. The app says so rather than hiding it.
- In reference search, refinement of the reported hits (full traceback) runs
  on the root process after the parallel scoring phase. Its time is reported
  separately (`refinement_ms`).
- Results are limited to the local library. Identity is not identification
  confidence, and no species identification is claimed.
