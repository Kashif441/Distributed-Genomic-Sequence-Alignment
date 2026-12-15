# GenomeAlign Studio — Instructor Demonstration Guide (≈10 minutes)

**Before the demo** (in Ubuntu / WSL, from the repository root):

```sh
make && make test-cpp                                     # ~30 s sanity check
~/venvs/genomealign/bin/streamlit run app/streamlit_app.py --server.address 127.0.0.1
```

First-time installation is described in the [README](../README.md#quick-start-fresh-clone-ubuntu-or-wsl2).

Open `http://127.0.0.1:8501` in Chrome, and click through every page once so
that caches are warm. The sun/moon button in the navigation bar switches theme.

**Short version:** on the Home page click **Run the live demo**. It searches a
300-base *E. coli* fragment against all 1,000 records and opens the results (steps 3–5).

| # | Step | Where | What to show and say |
|---|---|---|---|
| 1 | Landing page | **Home** | Headline and helix artwork. The tiles count the genuine NCBI records and the engines detected *on this machine*. The four engine cards show live availability. |
| 2 | Genuine references | **Datasets → Browse records** | Filter by category. Every row has an accession, organism, gene, length, GC % and an "NCBI ↗" link to the real record. Open the inspector, for example *Escherichia coli* 16S rRNA `NR_114042.1`. |
| 3 | Submit a query | Inspector → **Use as search query**, *or* **Reference Search → Fragment of a reference** | Insert a 300-base fragment of a genuine record. This is a controlled test, so we know the correct answer. |
| 4 | Run the search | **Reference Search** | Choose *All genuine references*, engine **OpenMP · 8 threads**, then **Run reference search**. Point out the number of comparisons (1,000 references × 2 strands = 2,000) and the measured engine time. |
| 5 | Inspect matches | Results table + **Alignment inspector** | The source ranks first with 100 % identity and 100 % coverage. Its close relatives follow (for *E. coli*: *Phytobacter*, *Yersinia*, *Klebsiella*, *Salmonella*). Read the note aloud: the search is limited to the library, and identity is not identification confidence. |
| 6 | Pairwise alignment | **Pairwise** | The default inputs are the plan's known-answer case (`ACGTACGT` vs `ACGTCGT`). Align: score **12**, `ACGTACGT` / `ACGT-CGT`, identity **87.5 %**. |
| 7 | Scoring matrix | Same page | The heatmap shows the genuine C++ matrix values, with the gold traceback path. Hover over cells. |
| 8 | Compare engines | Re-run step 4 with **MPI · 4 processes** and **Hybrid · 2 × 4** | Same ranking and scores, a different engine label and time. MPI runs also show the *Work distribution across MPI ranks* chart (longest-processing-time balancing). |
| 9 | Performance charts | **Performance → Recorded benchmark results** | Speedup and efficiency against workers, with the ideal line, plus median runtime with min–max whiskers. Optionally run a small live benchmark (pairwise 2000, 3 repetitions). |
| 10 | Explain the PDC concepts | **About** | Anti-diagonal wavefront diagram (OpenMP), column-block pipeline (MPI), hybrid model, architecture. Close on why speedup is sub-linear here: shared power budget, P-cores and E-cores, synchronisation and communication. |

## Fallback commands (terminal only)

```sh
build/genome_align --seq1 ACGTACGT --seq2 ACGTCGT          # score 12
mpirun --use-hwthread-cpus --bind-to none -np 4 build/genome_align_mpi search \
  --query-file data/synthetic/len1000/query.fasta --library data/synthetic/len1000/references.fasta --top 3
~/venvs/genomealign/bin/python scripts/benchmark.py --task pairwise --pair-length 3000 --repetitions 3
```
