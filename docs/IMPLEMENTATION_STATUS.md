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

### Phase 2 — Genuine biological datasets ✅
- `scripts/download_dataset.py` + `genomealign/ncbi.py`: NCBI E-utilities
  (`esearch`, `efetch` GenBank XML) with tool identification, optional
  `NCBI_API_KEY`/`NCBI_EMAIL`, rate limiting (≤3 req/s), retries with backoff,
  duplicate detection by accession and base accession, `--accession` imports,
  `--refresh`.
- Executed 2026-12-15: **70 genuine records** downloaded (20 bacterial 16S
  rRNA `NR_`, 20 animal COI, 15 plant rbcL, 15 human RefSeq Select mRNA `NM_`).
  Two targets were initially missed because NCBI renamed the taxa; requested
  as *Magallana gigas* and *Lathyrus oleraceus*, and found. 5 IUPAC ambiguity
  codes were converted to N and recorded per record.
- Verified: the C++ strict FASTA parser loads all four files. An exact
  400-base fragment of `NR_114042.1` (*E. coli* 16S) ranks its source first
  (score 800, 100 % identity, 100 % coverage), then *Klebsiella* (96.3 %) and
  *Salmonella* (95.5 %). Serial, OpenMP·8 and MPI·4 rankings are identical.
  MPI LPT balance: 15.7–16.1 M cells per rank.
- Files: `data/sources.json`, `data/real/*.fasta`, `data/metadata.json`, `data/README.md`, `genomealign/{config,fasta,ncbi,datasets}.py`.

- Expanded 2026-12-15 to **1,000 genuine records** (400 bacterial 16S, 270 animal
  COI, 205 plant rbcL, 125 human mRNA; 1,382,382 bp) with
  `python scripts/download_dataset.py --expand`. Bulk queries and targets are
  `bulk_term`/`bulk_target` in `data/sources.json`; one record per organism (per gene for human).

### Phase 3 — Synthetic generator ✅
- `scripts/generate_dataset.py` + `genomealign/synthetic.py`: configurable
  length, seed, substitution/insertion/deletion rates, reference count and
  query length. Related sequences are derived from one ancestor. Datasets are
  marked `"synthetic": true` and use `SYN_` identifiers.
- Standard sets generated: `len100` (256 refs), `len500` (128), `len1000` (96), `len2000` (64).
- Reproducibility verified: regeneration produced byte-identical files (`md5sum -c` OK).
- Known-answer fixtures: `data/test_cases/known_answers.json` (7 alignment cases, 4 invalid inputs).

### Phase 10 — Benchmark methodology finding
The first full benchmark run (5 repetitions, configurations run back-to-back
in fixed order) showed **time-correlated drift**. Pairwise sequential went
495 → 487 → 397 → 236 → 282 ms across consecutive identical runs, which made
"1-worker" parallel runs look 1.7× faster than sequential. The harness was
changed to run configurations **interleaved round-robin with a rotating
order**. The confounded run is preserved in
`results/benchmarks/archive_sequential_order/` with an explanation, and is not
used by the app.

### Phase 8 — Streamlit frontend ✅
- Entry point `app/streamlit_app.py` with six pages in `app/views/` (Home,
  Reference Search, Pairwise, Datasets, Performance, About). The custom top
  navigation, CSS design system and components are in `app/ui.py`; generated
  SVG artwork and diagrams are in `app/assets.py`; Plotly charts are in
  `app/plots.py`. Manrope and JetBrains Mono (OFL) are served locally from
  `app/static/fonts/`. There is no CDN dependency.
- Palette: forest #142820, muted forest #304B3C, sage #C4E6AD, ivory #F5F3E9
  and gold #B99762. Body text is #142820 on #F5F3E9. Secondary text is
  #3D5246.
- Only engines detected on the machine are offered. Every number shown comes
  from engine JSON or saved benchmark CSVs. The scoring-matrix heatmap shows
  the matrix exported by the C++ engine (limit: 300 per side, 40,000 cells).
- **Visual inspection (headless Chrome via the DevTools protocol, 1440 px):**
  every page was rendered, and the search and pairwise flows were driven by
  clicking the real buttons.
  - Search: the `NR_114042.1:1-300` fragment ranks *E. coli* first (score
    597, 99.7 %; the 0.3 % is one N, which is never counted as a match),
    followed by *Salmonella* (97.3 %) and *Klebsiella* (94.3 %).
  - Pairwise: ACGTACGT vs ACGTCGT gives score 12, `ACGTACGT`/`ACGT-CGT` and
    87.5 %, and the traceback is drawn on the heatmap.
  - Issues found and fixed:
    - The decorative blob spilled over the cards.
    - The footer was missing after `st.stop()`.
    - Plotly titles and legends overlapped.
    - Rotated runtime labels collided with the legend.
    - The diagram caption was clipped.
    - The benchmark table was truncated.
    - Workspace card heights were uneven.
    - A misleading line joined the two Hybrid layouts that both have
      8 workers; Hybrid is now drawn as markers.
    - Sub-10 µs runtimes printed as "0.00 ms" and now read "< 0.01 ms".
- Note for development: Streamlit caches imported helper modules (`ui`,
  `plots`), so the server must be restarted to see changes to them.

<a id="benchmarks"></a>

### Phase 10 — Benchmarks ✅
Commands: `python scripts/benchmark.py` (the standard suite) or the
Performance page. Each run used 7 measured repetitions after 1 warm-up, with
configurations interleaved round-robin and the order rotated every round.
"Median ms" is the engine-reported computation time. Wall time, including
process start-up and `mpirun`, is in the CSVs. Speedup is the sequential
median divided by the configuration median. Efficiency is speedup ÷ workers
× 100. Every configuration returned **the same score, coordinates and
alignment as the sequential engine**. Raw measurements:
`results/benchmarks/*_raw.csv`.

Hardware: Intel i7-1355U, 12 logical CPUs (2 performance cores with
hyper-threading + 8 efficiency cores), WSL2 Ubuntu with ~3.6 GB RAM, g++ 15.2
`-O2`, Open MPI, mpirun `--use-hwthread-cpus --bind-to none`.

#### search · synthetic len1000 — `20261215-051516-search-len1000_summary.csv`

| Configuration | Workers | Median ms | Min–max ms | Std dev ms | Speedup | Efficiency | Same result as serial |
|---|---:|---:|---:|---:|---:|---:|:---:|
| Sequential | 1 | 1255.4 | 869.6–1338.5 | 152.2 | 1.00× | 100 % | yes |
| OpenMP · 1 threads | 1 | 1214.8 | 704.6–1466.2 | 256.2 | 1.03× | 103 % | yes |
| MPI · 1 processes | 1 | 803.1 | 670.7–1442.5 | 257.2 | 1.56× | 156 % | yes |
| OpenMP · 2 threads | 2 | 559.9 | 432.7–678.0 | 84.5 | 2.24× | 112 % | yes |
| MPI · 2 processes | 2 | 466.3 | 442.9–726.6 | 127.4 | 2.69× | 135 % | yes |
| OpenMP · 4 threads | 4 | 351.0 | 335.1–513.2 | 72.3 | 3.58× | 89 % | yes |
| MPI · 4 processes | 4 | 408.2 | 366.1–631.0 | 112.0 | 3.08× | 77 % | yes |
| OpenMP · 8 threads | 8 | 339.2 | 294.1–494.6 | 80.4 | 3.70× | 46 % | yes |
| MPI · 8 processes | 8 | 335.1 | 253.0–769.8 | 174.8 | 3.75× | 47 % | yes |
| Hybrid · 2 × 2 | 4 | 379.6 | 332.7–542.4 | 76.9 | 3.31× | 83 % | yes |
| Hybrid · 2 × 4 | 8 | 327.0 | 258.5–515.2 | 93.2 | 3.84× | 48 % | yes |
| Hybrid · 4 × 2 | 8 | 461.2 | 271.7–523.6 | 84.5 | 2.72× | 34 % | yes |

#### search · synthetic len2000 — `20261215-051920-search-len2000_summary.csv`

| Configuration | Workers | Median ms | Min–max ms | Std dev ms | Speedup | Efficiency | Same result as serial |
|---|---:|---:|---:|---:|---:|---:|:---:|
| Sequential | 1 | 3172.4 | 2333.7–4722.3 | 820.8 | 1.00× | 100 % | yes |
| OpenMP · 1 threads | 1 | 3713.4 | 2680.8–4259.8 | 650.0 | 0.85× | 85 % | yes |
| MPI · 1 processes | 1 | 3268.6 | 2246.2–5449.2 | 1287.9 | 0.97× | 97 % | yes |
| OpenMP · 2 threads | 2 | 2000.9 | 1412.4–2977.4 | 526.5 | 1.59× | 79 % | yes |
| MPI · 2 processes | 2 | 1790.3 | 1549.3–4588.8 | 1062.7 | 1.77× | 89 % | yes |
| OpenMP · 4 threads | 4 | 1580.2 | 1163.6–1905.9 | 277.3 | 2.01× | 50 % | yes |
| MPI · 4 processes | 4 | 1786.8 | 1237.4–2001.2 | 256.7 | 1.78× | 44 % | yes |
| OpenMP · 8 threads | 8 | 1285.9 | 888.7–1585.3 | 211.5 | 2.47× | 31 % | yes |
| MPI · 8 processes | 8 | 1471.0 | 986.0–1668.8 | 228.2 | 2.16× | 27 % | yes |
| Hybrid · 2 × 2 | 4 | 1502.2 | 1176.9–2359.7 | 450.0 | 2.11× | 53 % | yes |
| Hybrid · 2 × 4 | 8 | 1413.4 | 1254.5–1690.1 | 163.1 | 2.24× | 28 % | yes |
| Hybrid · 4 × 2 | 8 | 1448.0 | 978.5–1778.8 | 294.1 | 2.19× | 27 % | yes |

#### pairwise · 4000 × 4000 — `20261215-052052-pairwise-pair4000_summary.csv`

| Configuration | Workers | Median ms | Min–max ms | Std dev ms | Speedup | Efficiency | Same result as serial |
|---|---:|---:|---:|---:|---:|---:|:---:|
| Sequential | 1 | 745.5 | 459.1–1163.6 | 237.7 | 1.00× | 100 % | yes |
| OpenMP · 1 threads | 1 | 585.8 | 347.5–714.0 | 145.4 | 1.27× | 127 % | yes |
| MPI · 1 processes | 1 | 575.4 | 267.4–782.0 | 192.6 | 1.30× | 130 % | yes |
| OpenMP · 2 threads | 2 | 349.4 | 191.5–872.4 | 218.8 | 2.13× | 107 % | yes |
| MPI · 2 processes | 2 | 238.0 | 160.1–618.8 | 173.4 | 3.13× | 157 % | yes |
| OpenMP · 4 threads | 4 | 293.3 | 185.6–782.6 | 199.9 | 2.54× | 64 % | yes |
| MPI · 4 processes | 4 | 175.0 | 152.8–748.6 | 215.1 | 4.26× | 106 % | yes |
| OpenMP · 8 threads | 8 | 599.4 | 289.4–2260.9 | 663.9 | 1.24× | 16 % | yes |
| MPI · 8 processes | 8 | 358.7 | 117.9–768.8 | 204.8 | 2.08× | 26 % | yes |
| Hybrid · 2 × 2 | 4 | 541.8 | 194.8–1946.4 | 598.2 | 1.38× | 34 % | yes |
| Hybrid · 2 × 4 | 8 | 409.5 | 270.8–1123.5 | 334.4 | 1.82× | 23 % | yes |
| Hybrid · 4 × 2 | 8 | 299.9 | 109.7–424.8 | 102.2 | 2.49× | 31 % | yes |

**Interpretation (honest reading of noisy laptop data):**
- These measurements are noisy. Standard deviations reach 20–100 % of the
  median because this is a laptop under a desktop OS. Frequency boost,
  thermal throttling and the scheduler placing threads on fast P-cores or
  slow E-cores all change from run to run. Interleaving removes systematic
  drift, but not this variance. Treat differences under ~30 % as not
  significant.
- **Search scales best**, because references are independent. len1000
  reaches about 3.6–3.8× at 4–8 workers. Efficiency falls well below 100 %
  beyond 4 workers: only 2 of the 12 logical CPUs are fast P-cores, and 8
  workers saturate memory bandwidth and the E-cores. len2000 has fewer, longer
  comparisons (64 references × 2 strands) and scales less (≈2–2.5×).
- **Parallel is sometimes slower.** With one worker, OpenMP is 0.85× of
  sequential for len2000 (scheduling and wavefront overhead with nothing to
  share). In pairwise, OpenMP with 8 threads (1.24×) is slower than with 2 or
  4 threads, with a very wide 289–2261 ms spread. The anti-diagonal wavefront
  synchronises once per diagonal and stalls whenever one thread lands on a
  slow or busy core.
- **Efficiency above 100 % at 1–2 workers is not real superlinear speedup.**
  It comes from a noisy sequential baseline (pairwise sd 238 ms on a 746 ms
  median), and possibly from better cache locality in the tiled and
  column-block kernels compared with the sequential row-major fill. The
  second explanation is a hypothesis that was not separately measured.
- **MPI pairwise outperformed OpenMP pairwise here** (4.26× at 4 processes).
  Each rank works on a contiguous column block with only boundary messages,
  whereas OpenMP synchronises the whole team on every tile diagonal. At 8
  processes, communication and pipeline fill reduce the gain (2.08×).
- **Hybrid** does not beat the better pure model on this single-socket
  machine. Its benefit, fewer MPI messages across nodes, needs a multi-node
  cluster, which was not available.
- An earlier, confounded run is archived in
  `results/benchmarks/archive_sequential_order/` (see the methodology finding
  above).

### Frontend optimisation and dark mode ✅ (2026-12-15)
- Cached library, metadata, benchmark runs and figures (`app/data_cache.py`);
  fragments for the inspectors and dataset browser; light HTML tables instead
  of canvas grids; file watcher off (it polled the slow `/mnt/c` mount).
- Navigation latency in headless Chrome (click to last DOM change, second
  visit, one run each; "before" had 70 records, "after" 1,000):

  | Page | Before (ms) | After (ms) |
  |---|---|---|
  | Datasets | 2237 | 517 |
  | Performance | 1500 | 426 |
  | Reference Search | 773 | 335 |
  | Pairwise | 684 | 311 |
  | About | 609 | 316 |
  | Home | 737 | 466 |

- Light and dark themes share one token set in `app/ui.py`; the navigation-bar
  toggle keeps its state across pages in a session (a full browser reload returns to light).
- Landing page: academic and toolchain labels removed; one-click demo searches
  a 300-base fragment of *E. coli* `NR_114042.1` against all genuine records.

## Tests executed (final run, 2026-12-15, after `make clean && make`)
| Command | Result |
|---|---|
| `make` | Both binaries built with `-Wall -Wextra -Wpedantic`, no warnings |
| `make test-cpp` | `All Smith-Waterman tests passed (404 checks).` · `All CLI JSON tests passed (6 groups).` |
| `make test-mpi` | `All MPI and hybrid tests passed (pairwise, search, error handling).` |
| `make test-python` | `Ran 27 tests … OK` (FASTA, datasets, synthetic, benchmark statistics, engine integration on every mode, genuine-fragment search forward and reverse complement, timeout kill, Streamlit AppTest of all pages and both workflows) |

A `ResourceWarning` from the timeout test was fixed by closing the pipes
after the engine's process group is killed (`genomealign/engine.py`).

### Submission check (2026-12-15)
- `make clean`, `make` (no warnings) and `make test` pass in the working copy, and in a
  fresh GitHub clone with a new virtual environment built from `requirements.txt`.
- Engines: for one random genuine query per category (300 bases, all 1,000 references), all four
  engines returned identical top-5 hits; five pairwise cases also gave identical alignments.
- Data: 1,000 unique accessions, all with metadata. 60 randomly chosen records
  were downloaded again from NCBI and all 60 sequences were identical.
- Browser (headless Chrome): six pages, both themes, widths 1440/820/390: no exceptions and no
  page-level horizontal overflow. Accession import, FASTA upload, synthetic generation, every
  download button, the demo, all engines, the scoring matrix and a live benchmark
  (12 configurations, all matching the sequential result) were exercised.
- Fixed: dataset counts stayed stale until the next interaction after an import; the navigation
  overlapped the logo on narrow screens; the theme icon was faint in light mode; outdated
  record counts and URLs in the documentation.

- Final re-run on commit `a8e09f7`: clean build without warnings, `make test` passed in full
  (404 C++ checks, 6 CLI groups, MPI/hybrid suite, 27 Python tests). The demo, all four engines,
  downloads, the scoring matrix, theme switching and a live benchmark were checked again in the
  browser. No bugs found and no code changed.

## Files added or modified (summary)
- C++: `include/{smith_waterman,sw_kernels,reference_search,json_output,cli,distributed}.h`,
  `src/{main,cli,json_output,reference_search,smith_waterman_serial,smith_waterman_openmp,smith_waterman_mpi,smith_waterman_hybrid}.cpp`, `Makefile`.
- Python: `genomealign/{config,fasta,ncbi,datasets,synthetic,engine,benchmark}.py`,
  `scripts/{download_dataset,generate_dataset,benchmark}.py`.
- App: `app/streamlit_app.py`, `app/{ui,assets,plots}.py`, `app/views/*.py`,
  `app/static/fonts/*`, `.streamlit/config.toml`.
- Data: `data/sources.json`, `data/real/*.fasta`, `data/metadata.json`,
  `data/synthetic/len*/`, `data/test_cases/known_answers.json`, `data/README.md`.
- Tests: `tests/test_smith_waterman.cpp`, `tests/test_cli.py`, `tests/test_mpi.py`,
  `tests/test_py_core.py`, `tests/test_py_app.py`.
- Docs: `README.md`, `docs/DEMO_GUIDE.md`, this file. The temporary `web/` UI was removed.

## Known limitations
- MPI and Hybrid run on one machine only. No multi-node cluster was available,
  so communication costs are those of shared memory, not a network.
- Benchmarks come from a single laptop under variable load (see above). They
  are not representative of dedicated HPC hardware.
- Search uses a fixed linear gap penalty (no affine gaps). Results are
  limited to the 1,000-record local library and are not species identification.
- Matrix visualisation is limited to 300 × 300 (40,000 cells). Pairwise is
  limited to 36 M cells and search to 5,000-base queries, to stay within the
  ~3.6 GB available in WSL.
- Importing from NCBI needs internet access. Imported records are
  stored in `data/real/imported.fasta`; uploads live in `data/custom/` (git-ignored).
- The theme choice lasts for the browser session; a full page reload returns to light.
- 25 of the 1,000 genuine records share a sequence with another record (related
  species with identical marker regions), so such matches tie and are ordered by library position.

