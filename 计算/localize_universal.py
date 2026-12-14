"""Finite certificate for the unrestricted interval localization theorem.

Run python -B localize_universal.py. Uses only Python integers and Fraction.
See 高度集合局部化.md for the two Cantor sets and the gap argument.
"""

from collections import deque
from fractions import Fraction as F


A = (2, 1)
START = (2, 1, 8)
REMOVED = {((6, 3, 8), 1), ((8, 6, 3), 0)}
WORD = (
    "101111111111111110111111011011111111101111111111111110111111111011"
    "111111111111101111111110111111111111111011111111101111111111111110"
    "111111111011111111111111101111111110111111111111111011111110111111"
)


def main_step(d, k, a):
    """Check both branches explicitly, retaining just the unique interior one."""
    z = 2 * k + a
    choices = ((d + 1, z), (d - 1, z - d - 1))
    [answer] = [(h, j) for h, j in choices if 0 <= j < h]
    return answer


def small_word():
    assert len(WORD) == 198 and "00" not in WORD and WORD.endswith("1")
    initial = {(d, k) for d in range(2, 23, 2) for k in range(d)}
    assert len(initial) == 132
    states = initial
    for a in map(int, WORD):
        states = {main_step(d, k, a) for d, k in states}
    assert states == {A}
    print("Finite synchronization:", len(initial), "states,", len(WORD), "bits.")


def threshold(g):
    return F(2, 3 * 2 ** (g - 1))


def timer(d, a, g):
    # Choose the largest index with threshold at least the required bound.
    lower = max(2 * threshold(g) - a, threshold(8))
    if d % 2 == 0 and a == 1:
        lower = max(lower, threshold(4))
    if d % 2 == 1 and a == 0:
        lower = max(lower, threshold(5))
    if lower >= 1:
        return None
    candidates = [j for j in range(1, 9) if threshold(j) >= lower]
    j = max(candidates)
    assert lower == threshold(j)
    return j


def safe_graph():
    todo = deque([START])
    graph = {}
    parents = {}
    while todo:
        s = todo.popleft()
        if s in graph:
            continue
        d, k, g = s
        graph[s] = {}
        for a in (0, 1):
            j = timer(d, a, g)
            h, i = main_step(d, k, a)
            if j is None or h > 8 or (s, a) in REMOVED:
                continue
            t = h, i, j
            graph[s][a] = t
            parents.setdefault(t, set()).add(s)
            todo.append(t)
    live = set()
    todo.append(START)
    while todo:
        t = todo.popleft()
        if t in live:
            continue
        live.add(t)
        todo.extend(parents.get(t, ()))
    return {s: {a: t for a, t in graph[s].items() if t in live} for s in live}


def endpoint(graph, s, rule):
    # Follow lexicographically first/last live bit until a state repeats.
    # If two prefixes of lengths m<n have integers b,c and identical future
    # digits, the original endpoint is (c-b)/(2**n-2**m).
    seen = {}
    n = c = 0
    while s not in seen:
        seen[s] = n, c
        a = rule(graph[s])
        n += 1
        c = 2 * c + a
        s = graph[s][a]
    m, b = seen[s]
    return F(c - b, 2**n - 2**m)


def anchor():
    graph = safe_graph()
    bounds = {s: (endpoint(graph, s, min), endpoint(graph, s, max))
              for s in graph}
    left, right = [], []
    for s, row in graph.items():
        lo, hi = bounds[s]
        assert 0 < lo < hi <= 1
        children = {a: tuple((a + x) / 2 for x in bounds[t])
                    for a, t in row.items()}
        assert lo == children[min(row)][0] and hi == children[max(row)][1]
        if len(row) == 2:
            end_left, start_right = children[0][1], children[1][0]
            gap = start_right - end_left
            assert gap > 0
            left.append((end_left - lo) / gap)
            right.append((hi - start_right) / gap)
    assert len(graph) == 46 and len(left) == 36
    assert bounds[START] == (F(13, 480), 1)
    assert min(left) == F(8, 13) and min(right) == F(32, 13)
    assert all(timer(1, 1, timer(2, 1, g)) == 8 for g in range(1, 9))
    print("Anchor:", len(graph), "vertices,", len(left), "splits,",
          "hull", bounds[START], "minimum ratios", min(left), min(right))


def target():
    # A gap is at a slope h with both children available. We upper-bound
    # the children's minima p,q at slopes h+1,h-1 and check both ratios.
    def margins(h, p, q):
        return h + 1 - p - F(13, 32) * q, h - 1 - F(21, 8) * q

    for h in range(2, 16):
        assert min(margins(h, F(h + 5, 16), F(h + 3, 16))) > 0

    def affine(h):
        e = F(h, 2**13)
        return margins(h, F(5 * h + 8, 6) + e, F(h + 1, 3) + e)

    assert min(affine(16)) > 0
    assert all(b > a for a, b in zip(affine(16), affine(17)))
    assert F(5 * 24, 4**24) < F(13, 480)
    print("Target: universal strict bounds 13/32 and 13/8 verified.")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run without -O: assertions are part of the proof.")
    small_word()
    anchor()
    target()
