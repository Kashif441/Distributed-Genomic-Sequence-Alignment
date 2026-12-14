# GenomeAlign Studio — Implementation Status

Living log for resuming work. Every "passed" entry below was actually executed.
Specification: [IMPLEMENTATION_PLAN.md](IMPLEMENTATION_PLAN.md).

## Environment (verified 2026-12-15)

| Item | Value |
|---|---|
| Host | Windows 11 + Ubuntu WSL2 (`wsl -d Ubuntu`) |
| CPU | Intel Core i7-1355U — WSL reports 12 logical CPUs (6 "cores" x 2 threads) |
| RAM visible to WSL | ~3 GB |
| Compiler | g++ 15.2.0 (Ubuntu), `-std=c++17 -O2 -fopenmp` |
| MPI | Open MPI (`mpic++`, `mpirun`); `MPI_THREAD_FUNNELED` granted |
| Python | 3.14.4 in `~/venvs/genomealign` (streamlit 1.68.0, plotly 7.2.0, pandas 3.1.2, numpy 2.5.5, requests 2.34.2) |
| Internet | NCBI E-utilities reachable (HTTP 200) |

## Discrepancies found at start

- The plan states a basic Streamlit frontend and FASTA upload were already
  implemented. **They are not present in this copy of the repository** (only
  the C++ CLI and tests exist). They are being built in this session.
- `IMPLEMENTATION_PLAN.md` was located in `build/docs/` (which `make clean`
  deletes). It was copied to `docs/IMPLEMENTATION_PLAN.md`.
- The `build/genome_align` shipped in the archive was a Linux ELF; it was rebuilt in WSL.
- The directory was not a git repository. A local repository was initialised
  (`git init`, baseline commit `594bec2`). Nothing has been pushed.

## Phase log

### Phase 0 — Baseline verification ✅
- `make clean && make` in WSL: compiled with no warnings.
- `make test`: `All Smith-Waterman tests passed.` / `All CLI JSON tests passed.`
- `genome_align --seq1 ACGT --seq2 AGT --match 2 --mismatch -1 --gap -1` → score 5, `ACGT`/`A-GT` (matches README).

### Phases 1, 4 (C++), 5, 6, 7, 9 (C++) — Computational engines ✅
Implemented together because all engines share one cell kernel
(`include/sw_kernels.h`), which guarantees identical recurrence, traceback
priority (diagonal > up > left) and tie-breaking (highest score, then smallest
row, then smallest column — the serial row-major rule).

Executables:
- `build/genome_align` — `--mode serial|openmp`, tasks `align` (default) and `search`.
- `build/genome_align_mpi` — `--mode mpi|hybrid`, same tasks; launched with `mpirun`.

Engine summary:
| Workload | Serial | OpenMP | MPI | Hybrid |
|---|---|---|---|---|
| Pairwise alignment (full traceback) | ✅ | ✅ blocked anti-diagonal wavefront | ✅ column-block distributed wavefront, pipelined boundary exchange, distributed traceback | ✅ MPI column blocks + OpenMP sub-tile wavefront inside each rank |
| Reference search (both strands) | ✅ | ✅ dynamic scheduling, largest-first | ✅ LPT reference assignment, point-to-point distribution, `MPI_Gatherv` | ✅ MPI distribution + OpenMP within each rank (`MPI_THREAD_FUNNELED`) |
| Matrix export (heatmap) | ✅ | ✅ | ❌ refused with a clear error (matrix is partitioned) | ❌ same |

Phase 1 additions: `alignment_length`, `matches`, `mismatches`, `gaps`,
`query_coverage_percent`, `reference_coverage_percent`, sequence lengths,
`engine` block. All original JSON keys are preserved.
**N-base rule:** a pair involving N always scores as a mismatch (even N/N) and
is never counted as an identical base. (Behaviour change from the original
code, which scored N/N as a match — required by the plan.)
Limits: 100,000 bases per pairwise sequence, 36M matrix cells, scores within
±100, matrix export ≤ 40,000 cells and ≤ 300 per side, search query ≤ 5,000
bases, reference record ≤ 7,000 bases, search workload ≤ 2×10^10 cells,
threads ≤ 64, MPI processes × threads ≤ CPUs (oversubscription refused).

Search design: a linear-memory score pass for every (reference, strand), then
the reported top hits are recomputed with the full traceback engine; the
refinement must reproduce the same score and end cell or the run fails.

Tests executed (WSL, 2026-12-15):
- `make test-cpp` → `All Smith-Waterman tests passed (404 checks).` and `All CLI JSON tests passed (6 groups).`
- `make test-mpi` → `All MPI and hybrid tests passed (pairwise, search, error handling).`
  (pairwise: 9 cases × mpi 1–4 ranks and hybrid 2×2, 3×2; search: 24-record library × mpi 1, 2, 4, 7 ranks and hybrid 2×3, 4×2, forward and reverse-complement queries, exact tie ordering).
- Plan known-answer case (ACGTACGT / ACGTCGT, +2/−1/−2): score 12, `ACGTACGT`/`ACGT-CGT`, 87.5 % on all four engines.

Files: `include/{smith_waterman,sw_kernels,reference_search,json_output,cli,distributed}.h`,
`src/{smith_waterman_serial,smith_waterman_openmp,smith_waterman_mpi,smith_waterman_hybrid,reference_search,json_output,cli,main}.cpp`,
`Makefile`, `tests/{test_smith_waterman.cpp,test_cli.py,test_mpi.py}`.

<!-- Subsequent phases are appended below as they are completed. -->
