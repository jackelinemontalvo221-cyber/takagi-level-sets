"""Reproducible bounded census; one JSON record per denominator.

All reduced non-dyadic p/q strictly between zero and 2/3, plus 2/3, are
included. A capped search never converts an unresolved result into a negative.
"""
import argparse
import json
import os
from collections import Counter
from math import gcd
from pathlib import Path
from rational_level_graph import analyze

def survey(q, band, budget):
    counts = Counter()
    records = []
    for p in range(1, 2 * q // 3 + 1):
        if gcd(p, q) != 1:
            continue
        r = analyze(p, q, band, budget)
        counts[r["kind"]] += 1
        # Reduced denominator q is shared by every row in this record.
        records.append([p, r["kind"], r["points"], r["states"], r["frontier"]])
    return {"q":q, "band":band, "budget":budget, "counts":dict(counts), "rows":records}

def main():
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--min-q", type=int, default=3)
    cli.add_argument("--max-q", type=int, required=True)
    cli.add_argument("--band", type=int, required=True)
    cli.add_argument("--budget", type=int, required=True)
    cli.add_argument("--out", type=Path, required=True)
    args = cli.parse_args()
    complete = set()
    if args.out.exists():
        for line in args.out.read_text(encoding="utf-8").splitlines():
            r = json.loads(line)
            assert r["band"] == args.band and r["budget"] == args.budget
            assert r["q"] not in complete
            complete.add(r["q"])
    with args.out.open("a", encoding="utf-8", newline="\n") as f:
        for q in range(max(3, args.min_q), args.max_q + 1):
            if q in complete or q & (q - 1) == 0:
                continue
            r = survey(q, args.band, args.budget)
            f.write(json.dumps(r, separators=(",", ":")) + "\n")
            f.flush()
            if q % 25 == 0:
                print("completed denominator",q,flush=True)

if __name__ == "__main__":
    main()
