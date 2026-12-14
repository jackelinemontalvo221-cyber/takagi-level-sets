"""Any open height interval contains a Cantor set of dimension > 97/100
of countably infinite Takagi fibers with finitely many accumulation points.

The timer encodes a lower bound on the next unread fractional part.
0 denotes 2/3, -1 denotes 1/3, r >= 1 denotes 2**(-r) * (2/3).
NONE means that all previously imposed inequalities have been met.
The independent transition audit is available as --audit.
"""
import argparse
from collections import deque
from fractions import Fraction
from math import log2

import numpy as np

from countable_pair_graph import MARKER, START, marker_row, move


NONE = 9
CORE = START[:4]


def threshold(timer):
    if timer == NONE:
        return Fraction(0)
    if timer == -1:
        return Fraction(1, 3)
    return Fraction(2, 3 << timer)


def update_timer(timer, parity, previous, bit):
    if timer == -1:
        timer = NONE if bit else 0
    elif timer == 0:
        if not bit:
            return None
        timer = -1
    elif bit:
        timer = NONE
    elif timer != NONE:
        timer -= 1

    if parity == 0 and bit:
        timer = min(timer, 3 if previous else 5)
    if parity == 1 and not bit:
        timer = min(timer, 4 if previous else 6)
    return timer


def step(state, bit, cap):
    d, k, e, j, previous, timer = state
    timer = update_timer(timer, d % 2, previous, bit)
    if timer is None:
        return None
    # Keep the latest digit read while the incoming slope was odd.
    if d % 2:
        previous = bit
    x, u, _ = move(d, k, bit)
    y, v, _ = move(e, j, bit)
    if max(x, y) > cap or (x, u) == (y, v):
        return None
    return x, u, y, v, previous, timer


def graph(cap):
    initial = step(CORE + (int(MARKER[-1]), NONE), 1, cap)
    states = [initial]
    index = {initial: 0}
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
            k = index[target]
            incoming[k].append(i)
            row.append(k)
        edges.append(row)

    terminals = {i for i, state in enumerate(states)
                 if state[:4] == CORE and state[5] != 0}
    live = set(terminals)
    queue = deque(live)
    while queue:
        for source in incoming[queue.popleft()]:
            if source not in live:
                live.add(source)
                queue.append(source)
    assert 0 in live
    counts = len(states), len(live), len(terminals)
    print("reachable, live, terminals:", counts, flush=True)
    del states, index, incoming
    ranks = {old: new for new, old in enumerate(sorted(live), start=1)}
    matrix = np.zeros((2, len(live)+1), dtype=np.int32)
    for source, rank in ranks.items():
        i, j = edges[source]
        matrix[0, rank] = ranks.get(i, 0)
        matrix[1, rank] = ranks.get(j, 0)
    return matrix, ranks[0], counts


def certify(matrix, initial, numerator, denominator, steps):
    assert 0 < denominator < numerator < 50000
    left, right = matrix
    v = np.full(len(left), 1 << 39, dtype=np.int64)
    v[0] = 0
    for i in range(1, steps+1):
        assert v.max() <= 1 << 45
        w = v[left] + v[right]
        lhs = (w[left]+w[right])*denominator
        if np.all(lhs >= numerator*v) and v[initial] > 0:
            print("step, initial weight:", i, int(v[initial]))
            print("dimension lower bound:", log2(numerator/denominator)/2)
            return i, int(v[initial])
        v = lhs // numerator
        if v.max() > 1 << 44:
            v //= 2
    raise RuntimeError("Iteration limit reached without a dimension certificate.")


def audit():
    # Arithmetic check of every threshold transition, including expired guards.
    for timer in (-1, 0, 1, 2, 3, 4, 5, 6, NONE):
        for parity in (0, 1):
            for prev in (0, 1):
                for bit in (0, 1):
                    limit = max(Fraction(0), 2*threshold(timer)-bit)
                    contact_limit = Fraction(0)
                    for d in range(2 + parity, 24, 2):
                        if (d+1-bit) % 2:
                            continue
                        k = (d+1-bit)//2
                        if parity == 0 and k % 2 != prev:
                            continue
                        if parity == 1 and d == 3 and prev != 1:
                            continue
                        contact_limit = max(contact_limit, Fraction(2, 3 << (d+1)))
                    new = update_timer(timer, parity, prev, bit)
                    if limit >= 1:
                        assert new is None
                    else:
                        assert new is not None
                        assert threshold(new) >= max(limit, contact_limit)
    assert MARKER == "100001100111111101"
    assert marker_row((2, 1)) == {(2, 1): 1, (6, 5): 2}
    assert marker_row((6, 5)) == {(6, 5): 1}
    # A contact needs at least three following zeros. Check the overlap
    # with both the next free word and the marker's other bits.
    assert [i for i in range(len(MARKER))
            if (MARKER+"1")[i+1:i+4] == "000"] == [0, 1]
    assert (MARKER+"1")[2:6] != "0000"
    print("threshold and marker audit passed")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--audit", action="store_true")
    parser.add_argument("--small", action="store_true")
    args = parser.parse_args()
    audit()
    if not args.audit:
        if args.small:
            matrix, start, counts = graph(16)
            assert 355**5 > 2**9 * 100**5
            certify(matrix, start, 355, 100, 1000)
        else:
            matrix, start, counts = graph(58)
            assert counts == (1473024, 1359032, 1)
            assert 38371**50 > 2**97 * 10000**50
            assert certify(matrix, start, 38371, 10000, 950) == (282, 461544566782)
