#!/usr/bin/env python3
"""Compare two policy benchmarks cell by cell (docs/solver_roadmap.md §6, M2).

    python3 tools/compare_policy_benchmark.py before.csv after.csv [--all]

Several files can be given for one side, separated by commas (the shards of a parallel run). Prints the verdict
counts, every cell whose verdict changed, and the time and work of the cells verified on both sides.
"""

import argparse
import csv
import sys
from collections import Counter


def read(paths):
    cells = {}
    for path in paths.split(","):
        with open(path, newline="", encoding="utf-8") as f:
            for row in csv.DictReader(f):
                cells[(row["model"], row["seed"], row["policy"])] = row
    return cells


def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("before")
    parser.add_argument("after")
    parser.add_argument("--all", action="store_true", help="also list the cells whose time changed by more than 2x")
    args = parser.parse_args()
    before, after = read(args.before), read(args.after)
    common = sorted(before.keys() & after.keys())
    if before.keys() ^ after.keys():
        print(f"note: {len(before.keys() ^ after.keys())} cell(s) are in one file only and are left out")

    lost = 0
    for seed in sorted({k[1] for k in common}):
        for policy in sorted({k[2] for k in common}):
            keys = [k for k in common if k[1:] == (seed, policy)]
            if not keys:
                continue
            b = Counter(before[k]["verdict"] for k in keys)
            a = Counter(after[k]["verdict"] for k in keys)
            both = [k for k in keys if before[k]["verdict"] == after[k]["verdict"] == "verified"]

            def total(cells, column, subset):
                return sum(float(cells[k][column]) for k in subset)

            print(f"\n== {policy}, {seed} guesses: {len(keys)} models")
            for verdict in sorted(b.keys() | a.keys()):
                print(f"   {verdict:13s} {b[verdict]:4d} -> {a[verdict]:4d}")
            print(f"   all cells: time {total(before, 'ms', keys) / 1000:.2f} s -> {total(after, 'ms', keys) / 1000:.2f} s")
            print(f"   verified on both sides ({len(both)}): time {total(before, 'ms', both):.0f} ms -> "
                  f"{total(after, 'ms', both):.0f} ms, block evaluations {total(before, 'block_evaluations', both):.0f} -> "
                  f"{total(after, 'block_evaluations', both):.0f}")
            for k in keys:
                vb, va = before[k]["verdict"], after[k]["verdict"]
                if vb != va:
                    tag = "GAINED" if va == "verified" else "LOST" if vb == "verified" else "changed"
                    lost += tag == "LOST"
                    print(f"   {tag:8s}{k[0]}: {vb} -> {va}  ({float(before[k]['ms']):.0f} -> {float(after[k]['ms']):.0f} ms)"
                          f"  {after[k]['detail'] or before[k]['detail']}")
            if args.all:
                for k in both:
                    tb, ta = float(before[k]["ms"]), float(after[k]["ms"])
                    if max(tb, ta) > 5.0 and (ta > 2 * tb or tb > 2 * ta):
                        print(f"   time    {k[0]}: {tb:.1f} -> {ta:.1f} ms")
    return 1 if lost else 0


if __name__ == "__main__":
    sys.exit(main())
