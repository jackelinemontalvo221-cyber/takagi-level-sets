"""Integer certificate for the third Cantor--Bendixson derivative at 2399/6325.
The first verification uses only a single positive-slope orbit for each of
three numerators. The second constructs the full signed binary-state graphs.
"""
from collections import Counter

from rational_level_graph import build_graph, components


Q = 6325


def positive_itinerary(p):
    """Track the unique strictly-positive continuation in the left half."""
    state = (1, 2*p)
    visited = {}
    exits = []
    while state not in visited:
        if len(visited) >= 2000:
            raise RuntimeError("The expected cycle has not been verified")
        d, v = state
        assert 0 < v < d*Q
        k = len(visited)
        visited[state] = k
        e = 2*v - (d+1)*Q
        assert e != 0
        if e < 0:
            state = (d+1, 2*v)
            continue
        if 3*e <= Q >> d:
            first = e << (d+1)
            outlets = []
            while 3*first <= 2*Q:
                outlets.append(first)
                first *= 4
            exits.append((k, d, v, tuple(outlets)))
        state = (d-1, e)
    preperiod = visited[state]
    return preperiod, len(visited)-preperiod, state, exits


def signed_rank(p, q=Q, band=128, budget=10_000):
    """Compute the rank and SCC inventory from the signed prefix equations."""
    states, edges, frontier = build_graph(p, q, band=band, budget=budget)
    assert not frontier
    cls, groups = components(edges)
    ranks = {}
    cycles = []
    for component_id in reversed(range(len(groups))):
        group = groups[component_id]
        internal = 0
        outside = []
        for node in group:
            row = edges[node]
            in_row = sum(cls[target] == component_id for _, target in row)
            assert in_row <= 1
            internal += in_row
            outside.extend(cls[target] for _, target in row if cls[target] != component_id)
        assert all(target > component_id for target in outside)
        rank = max((ranks[target] for target in outside), default=0)
        if internal:
            assert internal == len(group)
            rank += 1
            cycles.append((len(group), len(outside), rank))
        ranks[component_id] = rank
    return len(states), ranks[cls[0]], sorted(cycles)


def main():
    scalar = {
        2399: (1, 440, (2, 9596), [(1, 2, 9596, (1736,))]),
        1736: (275, 220, (18, 87146), [(337, 4, 15834, (1376,))]),
        1376: (423, 660, (58, 340466), []),
    }
    graph = {
        2399: (4057, 3, sorted([(440, 1, 3), (220, 1, 2), (660, 0, 1)]*2)),
        1736: (3168, 2, sorted([(220, 1, 2), (660, 0, 1)]*2)),
        1376: (2167, 1, [(660, 0, 1)]*2),
    }
    for p in scalar:
        orbit = positive_itinerary(p)
        full = signed_rank(p)
        assert orbit == scalar[p]
        assert full == graph[p]
        print(f"{p}/{Q}: positive orbit {orbit}, signed graph {full}")

    residues = []
    p = 2399
    while p not in residues:
        residues.append(p)
        p = 4*p % Q
    eligible = [p for p in residues if 3*p <= 2*Q]
    results = {p: signed_rank(p)[:2] for p in eligible}
    assert len(residues) == 110 and len(eligible) == 73
    assert Counter(rank for _, rank in results.values()) == {1: 12, 2: 38, 3: 23}
    divisible = {p: rank for p, (_, rank) in results.items() if p % 8 == 0}
    assert sorted(divisible.items()) == [
        (344, 1), (1376, 1), (1736, 2), (1896, 2), (2264, 2),
        (2544, 1), (3184, 2), (3304, 2), (3576, 2),
    ]
    print("Orbit length 110. Of 73 eligible numerators, ranks 1/2/3 occur 12/38/23 times.")
    print("Ranks of multiples of 8:", sorted(divisible.items()))
    print("Largest verified graph:", max(size for size, _ in results.values()), "states")


if __name__ == "__main__":
    main()
