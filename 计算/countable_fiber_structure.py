"""Cantor--Bendixson ranks and periodic path descriptions for a closed countable fiber.

The ranks in the output start at zero (isolated points). The field 'height'
is the least derivative index for which the resulting set is empty.
"""
import argparse
import json
from collections import Counter
from fractions import Fraction
from pathlib import Path

from rational_level_graph import build_graph, components


def prepare(p, q, band, budget):
    nodes, edges, frontier = build_graph(p, q, band, budget)
    if frontier:
        raise ValueError("Unresolved frontier, no rank certificate.")
    ids, groups = components(edges)
    exits = [[] for _ in groups]
    internal = {}
    for k, row in enumerate(edges):
        for bit, j in row:
            if ids[j] == ids[k]:
                if k in internal:
                    raise ValueError("Branching recurrent component, uncountable fiber.")
                internal[k] = (str(bit), j)
            else:
                exits[ids[k]].append((k, bit, j))
    return nodes, edges, ids, groups, exits, internal


def profile(graph):
    _, edges, ids, groups, exits, internal = graph
    profiles = [None] * len(groups)
    for i in reversed(range(len(groups))):
        k = groups[i][0]
        if k in internal:
            if not exits[i]:
                profiles[i] = [1]
            else:
                highest = max(len(profiles[ids[j]]) for _, _, j in exits[i])
                profiles[i] = [None] * highest + [1]
            continue
        assert len(groups[i]) == 1
        successors = [profiles[ids[j]] for _, j in edges[k]]
        values = []
        for r in range(max(map(len, successors))):
            entries = [s[r] for s in successors if r < len(s)]
            values.append(None if None in entries else sum(entries))
        profiles[i] = values
    return profiles[ids[0]]


def path_families(graph):
    """A singleton or an itinerary U W^n V ... terminal^infinity per schema."""
    _, edges, ids, groups, _, internal = graph
    def walk(k, prefix, stages):
        if k not in internal:
            for bit, j in edges[k]:
                yield from walk(j, prefix + str(bit), stages)
            return
        i = ids[k]
        cycle_edges = []
        cur = k
        while True:
            bit, j = internal[cur]
            cycle_edges.append((cur, bit))
            cur = j
            if cur == k:
                break
        assert len(cycle_edges) == len(groups[i])
        cycle = "".join(bit for _, bit in cycle_edges)
        yield stages, prefix, cycle
        offset = ""
        for cur, bit in cycle_edges:
            for b, j in edges[cur]:
                if ids[j] != i:
                    yield from walk(j, offset + str(b), stages + [(prefix, cycle)])
            offset += bit
    yield from walk(0, "", [])


def value(prefix, period):
    return (int(prefix or "0", 2) + Fraction(int(period, 2), 2**len(period) - 1)) / 2**len(prefix)


def main():
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("height", nargs="?", type=Fraction)
    cli.add_argument("--survey", nargs="+", type=Path)
    cli.add_argument("--band", type=int, default=128)
    cli.add_argument("--budget", type=int, default=12000)
    args = cli.parse_args()
    if args.survey:
        totals = Counter()
        by_rank = {}
        for f in args.survey:
            with f.open(encoding="utf8") as stream:
                for line in stream:
                    record = json.loads(line)
                    for p, kind, _, _, _ in record["rows"]:
                        if kind != "countably_infinite":
                            continue
                        q = record["q"]
                        ranks = profile(prepare(p, q, args.band, args.budget))
                        totals[len(ranks)] += 1
                        by_rank.setdefault(len(ranks), []).append(str(Fraction(p, q)))
        print(json.dumps({"counts_by_height":dict(totals),
                          "first_examples":{k:v[:10] for k,v in by_rank.items()}}, indent=2))
        return
    if args.height is None:
        cli.error("Please supply a rational height or --survey.")
    graph = prepare(args.height.numerator, args.height.denominator, args.band, args.budget)
    ranks = profile(graph)
    print("counts by rank (null = countably infinite):",json.dumps(ranks))
    for stages, prefix, period in path_families(graph):
        unpumped = "".join(pre for pre, _ in stages) + prefix
        print(json.dumps({"repeatable_segments":stages,"last_prefix":prefix,
                          "last_period":period,"zero_repetitions":str(value(unpumped, period))}))


if __name__ == "__main__":
    main()
