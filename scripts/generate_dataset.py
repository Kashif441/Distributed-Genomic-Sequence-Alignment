#!/usr/bin/env python3
"""Generate reproducible synthetic DNA datasets (clearly marked as synthetic).

Examples
  python scripts/generate_dataset.py --name demo --length 1000 --references 32 --seed 7
  python scripts/generate_dataset.py --standard      # the benchmark workloads
"""

from __future__ import annotations

import argparse
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent.parent))

from genomealign import synthetic  # noqa: E402

# Representative workloads used by the Performance Laboratory (plan section 7).
STANDARD = [
    synthetic.SyntheticSpec("len100", length=100, references=256, query_length=100, seed=100),
    synthetic.SyntheticSpec("len500", length=500, references=128, query_length=500, seed=500),
    synthetic.SyntheticSpec("len1000", length=1000, references=96, query_length=1000, seed=1000),
    synthetic.SyntheticSpec("len2000", length=2000, references=64, query_length=2000, seed=2000),
]


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__,
                                     formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--name")
    parser.add_argument("--length", type=int, default=1000)
    parser.add_argument("--references", type=int, default=32)
    parser.add_argument("--query-length", type=int, default=500)
    parser.add_argument("--seed", type=int, default=42)
    parser.add_argument("--substitution-rate", type=float, default=0.05)
    parser.add_argument("--insertion-rate", type=float, default=0.01)
    parser.add_argument("--deletion-rate", type=float, default=0.01)
    parser.add_argument("--standard", action="store_true", help="write the benchmark workloads")
    parser.add_argument("--overwrite", action="store_true")
    args = parser.parse_args()

    if args.standard:
        specs = STANDARD
    elif args.name:
        specs = [synthetic.SyntheticSpec(
            args.name, args.length, args.references, args.query_length, args.seed,
            args.substitution_rate, args.insertion_rate, args.deletion_rate)]
    else:
        parser.error("give --name or --standard")

    for spec in specs:
        try:
            folder = synthetic.write(synthetic.generate(spec), overwrite=args.overwrite)
        except (ValueError, FileExistsError) as error:
            print(f"{spec.name}: {error}", file=sys.stderr)
            return 1
        manifest = synthetic.load_manifest(spec.name)
        print(f"{folder}: {manifest['reference_count']} references "
              f"({manifest['reference_length_min']}-{manifest['reference_length_max']} bp), "
              f"query {manifest['query_length']} bp")
    return 0


if __name__ == "__main__":
    sys.exit(main())
