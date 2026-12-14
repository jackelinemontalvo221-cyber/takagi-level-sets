"""Positive-slope tracks for countably infinite level sets of the Takagi function.

The state is (first slope, first integer part, second slope, second integer
part, zero timer).  The first input bit of a free word must be one.  The
next marker also starts with one, so a pending timer may be discharged there.
All tests for the spectral lower bound are integer inequalities.
"""
import argparse
from collections import Counter, deque
from math import log2

import numpy as np

START = (2, 1, 6, 5, 0)
MARKER = "100001100111111101"


def marker_row(start):
    # Keep even the endpoint bins k=d until the marker ends. The next
    # fractional part is greater than 1/2, which rejects every such bin.
    states = Counter({start: 1})
    for digit in MARKER:
        following = Counter()
        for (d, k), count in states.items():
            z = 2*k + int(digit)
            if d == 0:
                choices = ((1, z), (1, z))
            else:
                choices = ((d+1, z), (d-1, z-d-1))
            for e, j in choices:
                if 0 <= j <= e:
                    following[e, j] += count
        states = following
    assert (0, 0) not in states
    return Counter({(d, k): m for (d, k), m in states.items() if k < d})


def move(d, k, bit):
    z = 2*k + bit
    if z <= d:
        return d+1, z, 0
    return d-1, z-d-1, d+1 if z == d+1 else 0


def step(state, bit, cap):
    d, i, e, j, guard = state
    if bit == 0 and guard == 1:
        return None
    x, k, u = move(d, i, bit)
    y, l, v = move(e, j, bit)
    if max(x, y) > cap or (x, k) == (y, l):
        return None
    guard = 0 if bit else max(0, guard-1)
    for timer in (u, v):
        if timer and (not guard or timer < guard):
            guard = timer
    return x, k, y, l, guard


def graph(cap):
    first = step(START, 1, cap)
    states = [first]
    index = {first: 0}
    incoming = [[]]
    edges = []
    for i, state in enumerate(states):
        row = []
        for bit in (0, 1):
            target = step(state, bit, cap)
            if target is None:
                row.append(-1)
                continue
            if target not in index:
                index[target] = len(states)
                states.append(target)
                incoming.append([])
            j = index[target]
            incoming[j].append(i)
            row.append(j)
        edges.append(row)

    terminals = {i for i, state in enumerate(states) if state[:4] == START[:4]}
    live = set(terminals)
    queue = deque(live)
    while queue:
        for source in incoming[queue.popleft()]:
            if source not in live:
                live.add(source)
                queue.append(source)
    assert 0 in live
    # Index 0 is a dummy with value zero for all missing edges.
    ranks = {old: i for i, old in enumerate(sorted(live), start=1)}
    targets = np.zeros((2, len(live)+1), dtype=np.int32)
    for source, rank in ranks.items():
        a, b = edges[source]
        targets[0, rank] = ranks.get(a, 0)
        targets[1, rank] = ranks.get(b, 0)
    print("reachable, live, terminals:", len(states), len(live), len(terminals), flush=True)
    return targets, ranks[0], [ranks[t] for t in terminals]


def lower_bound(targets, initial, numerator, denominator, limit):
    # Test A*v >= (numerator/denominator)*v. All products fit int64.
    assert 0 < denominator < numerator < 32768
    a, b = targets
    v = np.full(len(a), 1 << 39, dtype=np.int64)
    v[0] = 0
    for iteration in range(1, limit+1):
        assert v.max() <= 1 << 46
        lhs = (v[a] + v[b])*denominator
        rhs = v*numerator
        if np.all(lhs >= rhs) and v[initial] > 0:
            print("certificate at step", iteration, "initial weight", int(v[initial]))
            print("dimension at least log2(", numerator, "/", denominator, ") =",
                  log2(numerator/denominator))
            return iteration, int(v[initial])
        v = lhs // numerator
        if v.max() > 1 << 45:
            v //= 2
    raise RuntimeError("No certificate at this iteration limit.")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--cap", type=int, default=52)
    parser.add_argument("--numerator", type=int, default=19862)
    parser.add_argument("--denominator", type=int, default=10000)
    parser.add_argument("--limit", type=int, default=1500)
    args = parser.parse_args()
    if args.cap < 6:
        parser.error("Use a cap of at least 6.")
    assert marker_row((2, 1)) == {(2, 1): 1, (6, 5): 2}
    assert marker_row((6, 5)) == {(6, 5): 1}
    assert 19862**100 > 2**99 * 10000**100
    targets, initial, _ = graph(args.cap)
    result = lower_bound(targets, initial, args.numerator, args.denominator, args.limit)
    if (args.cap, args.numerator, args.denominator) == (52, 19862, 10000):
        assert result == (372, 609548607444)


if __name__ == "__main__":
    main()
