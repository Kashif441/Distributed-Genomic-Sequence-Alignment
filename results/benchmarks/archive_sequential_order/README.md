# Superseded benchmark run (kept for transparency)

These measurements are genuine, but the benchmark harness ran each
configuration's repetitions back-to-back in a fixed order (Sequential first).
The raw data shows time-correlated drift: e.g. pairwise Sequential went
495 -> 487 -> 397 -> 236 -> 282 ms over five consecutive repetitions, while
CPU work was identical. That drift was charged to whichever configuration ran
first, distorting speedups (e.g. "1-worker" parallel runs appearing 1.7x
faster than Sequential).

The harness now interleaves configurations round-robin with a rotating order
(genomealign/benchmark.py, run_benchmark). The runs in results/benchmarks/
replace these. They are not loaded by the application.
