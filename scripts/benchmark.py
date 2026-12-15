#!/usr/bin/env python3
"""Run measured benchmarks of Sequential, OpenMP, MPI and Hybrid engines.

Examples
  python scripts/benchmark.py                                  # standard suite
  python scripts/benchmark.py --task search --dataset len1000 --repetitions 5
  python scripts/benchmark.py --task pairwise --pair-length 4000

Results: results/benchmarks/<timestamp>-<tag>_{raw,summary}.csv + _hardware.json
"""

from __future__ import annotations

import argparse
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent.parent))

from genomealign import benchmark, engine  # noqa: E402

STANDARD_SUITE = [
    benchmark.Workload("search", "len1000"),
    benchmark.Workload("search", "len2000"),
    benchmark.Workload("pairwise", "pair4000", pair_length=4000),
]


def run(workload: benchmark.Workload, repetitions: int, warmup: int, max_workers: int | None):
    modes = tuple(engine.available_modes())
    plan = benchmark.BenchmarkPlan(workload, benchmark.standard_configurations(max_workers, modes),
                                   repetitions=repetitions, warmup=warmup)
    print(f"\n== {workload.label}: {len(plan.configurations)} configurations x "
          f"{repetitions} repetitions (+{warmup} warm-up)")

    def progress(done, total, label):
        print(f"\r   [{done:>3}/{total}] {label:<28}", end="", flush=True)

    raw = benchmark.run_benchmark(plan, progress)
    print()
    summary = benchmark.summarize(raw)
    tag = f"{workload.task}-{workload.dataset}"
    paths = benchmark.save_results(raw, summary, benchmark.hardware_info(), tag=tag)
    columns = ["configuration", "workers", "median_ms", "stdev_ms", "speedup",
               "efficiency_percent", "same_result_as_serial"]
    print(summary[columns].to_string(index=False, float_format=lambda v: f"{v:,.2f}"))
    print(f"   saved {paths['summary'].name}")


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__,
                                     formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--task", choices=["search", "pairwise"])
    parser.add_argument("--dataset", default="len1000", help="synthetic dataset for search")
    parser.add_argument("--pair-length", type=int, default=4000)
    parser.add_argument("--repetitions", type=int, default=3)
    parser.add_argument("--warmup", type=int, default=1)
    parser.add_argument("--max-workers", type=int)
    args = parser.parse_args()

    if args.task == "search":
        workloads = [benchmark.Workload("search", args.dataset)]
    elif args.task == "pairwise":
        workloads = [benchmark.Workload("pairwise", f"pair{args.pair_length}",
                                        pair_length=args.pair_length)]
    else:
        workloads = STANDARD_SUITE
    for workload in workloads:
        run(workload, args.repetitions, args.warmup, args.max_workers)
    return 0


if __name__ == "__main__":
    sys.exit(main())
