"""Classify local Takagi level sets by their representatives with D_j >= 0.

Uses the exact ordinary graph (with certified rational drift terminals) and
discards the reflected copy at each zero slope. Counts all local classes and
the subclass having infinitely many zeroes separately. A cut-off raises an
error, it does not count as a finite graph.

Examples:
    python local_level_graph.py 8/51
    python local_level_graph.py --threshold
    python local_level_graph.py --survey 1024
"""
import argparse
from collections import Counter, deque
from fractions import Fraction
from math import gcd

from rational_level_graph import components
from verify_drift_rays import discover_roots


def plus_graph(numerators, q, band, budget):
    nodes, edges, terminals, frontier = discover_roots(numerators, q, band, budget)
    if frontier:
        raise ValueError(f"Unresolved frontier at denominator {q}: {len(frontier)}")
    numbers = [i for i,s in enumerate(nodes) if s[0] >= 0]
    ids = {old:new for new,old in enumerate(numbers)}
    positive = [nodes[i] for i in numbers]
    rows = []
    closed_rays = set()
    for i in numbers:
        if i in terminals:
            closed_rays.add(ids[i])
        row = [(b, ids[j]) for b,j in edges[i] if nodes[i][0] != 0 or b==0]
        assert row or i in terminals
        rows.append(row)
    roots = [ids[i] for i in range(len(numerators))]
    return positive, rows, closed_rays, roots


def combine(values):
    if "continuum" in values:
        return "continuum"
    if "countably_infinite" in values:
        return "countably_infinite"
    return sum(values)


def classify_many(numerators, q, band=2048, budget=300000):
    nodes, edges, terminals, roots = plus_graph(numerators, q, band, budget)
    comp, groups = components(edges)
    all_paths = [0] * len(groups)
    accepting = [0] * len(groups)
    for i in reversed(range(len(groups))):
        group = groups[i]
        internal = 0
        outside = []
        for k in group:
            for _, j in edges[k]:
                if comp[j] == i:
                    internal += 1
                else:
                    assert comp[j] > i
                    outside.append(comp[j])
        has_zero = any(nodes[k][0] == 0 for k in group)
        if not internal:
            k, = group
            all_paths[i] = 1 if k in terminals else combine([all_paths[c] for c in outside])
            accepting[i] = combine([accepting[c] for c in outside])
            continue
        internal_accept = 0
        if has_zero:
            internal_accept = "continuum" if internal > len(group) else 1
        for arr, inside in ((all_paths, "continuum" if internal > len(group) else 1),
                            (accepting, internal_accept)):
            exit_total = combine([arr[c] for c in outside])
            if inside == "continuum" or exit_total == "continuum":
                arr[i] = "continuum"
            elif exit_total:
                arr[i] = "countably_infinite"
            else:
                arr[i] = inside
    return [(all_paths[comp[k]], accepting[comp[k]]) for k in roots]


def kind(value):
    return "finite" if isinstance(value,int) else value


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("height", nargs="?", type=Fraction)
    parser.add_argument("--threshold", action="store_true")
    parser.add_argument("--survey", type=int)
    args = parser.parse_args()
    if args.height:
        p, q = args.height.as_integer_ratio()
        print(args.height, classify_many([p],q)[0])
        return
    if not (args.threshold or args.survey):
        parser.error("Supply a height, --threshold, or --survey.")
    hi = 51 if args.threshold else args.survey
    samples = {}
    totals = Counter()
    for q in range(3,hi+1,2 if args.threshold else 1):
        if not q & (q-1):
            continue
        ps = [p for p in range(1,2*q//3+1) if gcd(p,q)==1]
        for p,(all_local,infinite_local) in zip(ps,classify_many(ps,q)):
            key = kind(all_local),kind(infinite_local)
            totals[key] += 1
            samples.setdefault(key, (p,q,all_local,infinite_local))
            if args.threshold and all_local == "continuum":
                print("continuum many different local sets:",p,q)
                assert q == 51
    print("counts:",dict(totals))
    print("first examples:",samples)
    if args.threshold:
        assert samples[("continuum","continuum")][:2] == (8,51)


if __name__ == "__main__":
    main()
