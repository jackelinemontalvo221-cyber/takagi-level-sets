"""Exact signed binary-state test for a rational level of the classical Takagi function.

A band limit produces a partial graph. A branching SCC is a positive
certificate even in a partial graph. In all other cases a frontier is
reported as unresolved. No floating point arithmetic enters the test.
"""
import argparse
from collections import Counter
from fractions import Fraction
from math import gcd

def children(state, q):
    d, v = state
    for bit, (e, w) in enumerate(((d + 1, 2 * v), (d - 1, 2 * v - q * (d + 1)))):
        if q * min(0, e) <= w and 3 * (w - q * max(0, e)) <= ((2 * q) >> abs(e)):
            yield bit, (e, w)

def build_graph(p, q, band=256, budget=50000):
    if q <= 0 or gcd(p, q) != 1 or not 0 <= 3 * p <= 2 * q:
        raise ValueError("Require a reduced p/q in [0, 2/3].")
    if band < 0 or budget < 1:
        raise ValueError("Require a nonnegative band and positive state budget.")
    root = (0, p)
    nodes = [root]
    ids = {root: 0}
    edges = []
    frontier = set()
    for s in nodes:
        row = []
        for bit, t in children(s, q):
            j = ids.get(t)
            if j is None:
                if abs(t[0]) > band or len(nodes) >= budget:
                    frontier.add(t)
                    row.append((bit, -1))
                    continue
                j = len(nodes)
                nodes.append(t)
                ids[t] = j
            row.append((bit, j))
        assert row
        edges.append(row)
    return nodes, edges, frontier

def components(edges):
    """Iterative Kosaraju, ignoring edges to the unexplored frontier."""
    back = [[] for _ in edges]
    for i, row in enumerate(edges):
        for _, j in row:
            if j >= 0:
                back[j].append(i)
    seen = set()
    finished = []
    for start in range(len(edges)):
        if start in seen:
            continue
        stack = [(start, False)]
        while stack:
            i, leaving = stack.pop()
            if leaving:
                finished.append(i)
            elif i not in seen:
                seen.add(i)
                stack.append((i, True))
                stack.extend((j, False) for _, j in edges[i] if j >= 0 and j not in seen)
    ids = [-1] * len(edges)
    groups = []
    for start in reversed(finished):
        if ids[start] >= 0:
            continue
        idx = len(groups)
        group, stack = [], [start]
        ids[start] = idx
        while stack:
            i = stack.pop()
            group.append(i)
            for j in back[i]:
                if ids[j] < 0:
                    ids[j] = idx
                    stack.append(j)
        groups.append(group)
    return ids, groups

def analyze(p, q, band=256, budget=50000):
    nodes, edges, frontier = build_graph(p, q, band, budget)
    ids, groups = components(edges)
    cycles = []
    for i, group in enumerate(groups):
        internal_counts = [sum(j >= 0 and ids[j] == i for _, j in edges[k]) for k in group]
        if not any(internal_counts):
            continue
        internal = sum(internal_counts)
        exits = sum(len(edges[k]) for k in group) - internal
        cycles.append({"id":i, "vertices":len(group), "internal_edges":internal,
                       "exit_edges":exits, "split":max(internal_counts)==2})
    point_count = None
    if any(c["split"] for c in cycles):
        kind = "continuum"
    elif frontier:
        kind = "unresolved"
    elif any(c["exit_edges"] for c in cycles):
        kind = "countably_infinite"
    else:
        kind = "finite"
        cyclic = {c["id"] for c in cycles}
        counts = [0] * len(groups)
        # The component identifiers follow the direction of the condensation DAG.
        for i in reversed(range(len(groups))):
            if i in cyclic:
                counts[i] = 1
            else:
                (k,) = groups[i]
                assert all(ids[j] > i for _, j in edges[k])
                counts[i] = sum(counts[ids[j]] for _, j in edges[k])
        # A dyadic x would have a path with unbounded d. A closed finite
        # graph thus has unique binary coding for every point in the fiber.
        point_count = counts[ids[0]]
    result = {"p":p, "q":q, "kind":kind, "points":point_count,
              "states":len(nodes), "edges":sum(map(len,edges)), "frontier":len(frontier),
              "max_slope":max(abs(d) for d, v in nodes), "cycles":cycles}
    return result

def main():
    import json
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("height", type=Fraction)
    cli.add_argument("--band", type=int, default=256)
    cli.add_argument("--budget", type=int, default=50000)
    args = cli.parse_args()
    print(json.dumps(analyze(args.height.numerator, args.height.denominator, args.band, args.budget),
                     indent=2))

if __name__ == "__main__":
    main()
