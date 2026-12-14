"""Reproduce the binary graph in He (Zenodo 24808515), §§4.1–4.2.
Uses only the standard library, with integer arithmetic and no slope cutoff.
"""
from collections import deque
from functools import lru_cache

D = 315
root = (0, 22)
edges = {}
todo = deque([root])
while todo:
    v = s, n = todo.popleft()
    if v in edges:
        continue
    edges[v] = []
    for a in (0, 1):
        b = s + 1 - 2 * a
        r = 2 * n - D * a * (1 + s)
        if b < 0:
            r -= D * b
            b = -b
        if 0 <= r and 3 * (r - D * b) * 2**b <= 2 * D:
            edges[v].append((a, (b, r)))
            todo.append((b, r))
    assert edges[v]


def reachable(v):
    reached = set()
    stack = [v]
    while stack:
        u = stack.pop()
        if u not in reached:
            reached.add(u)
            stack.extend(w for _, w in edges[u])
    return reached


reach = {v: reachable(v) for v in edges}
comp = {v: frozenset(w for w in reach[v] if v in reach[w]) for v in edges}
cycles = {comp[v] for v in edges if any(w in comp[v] for _, w in edges[v])}
exits = []
for group in cycles:
    for v in group:
        assert sum(w in group for _, w in edges[v]) == 1
        exits.extend((v, a, w) for a, w in edges[v] if w not in group)
assert len(edges) == 137 and sum(map(len, edges.values())) == 140
assert sorted(map(len, cycles)) == [24, 24]
assert exits == [((2, 478), 0, (3, 956))]
print("states =", len(edges), "edges =", sum(map(len, edges.values())))
print("cyclic components =", sorted(map(len, cycles)), "exits =", exits)


@lru_cache(None)
def first_entries(v):
    if comp[v] in cycles:
        return int((2, 478) in comp[v])
    return sum(first_entries(w) for _, w in edges[v])


print("prefixes entering the cycle with an exit =", first_entries(root))
assert first_entries(root) == 2

from fractions import Fraction as Q

# Trace the two left half-levels by Allaart, Theorem 3.1(ii).
y = Q(22, 315)
translation = Q(0)
scale = Q(1)
values = [y]
auxiliary = []
for k in [7, 7, 9, 9, 9, 8, 8, 9, 8, 7, 8]:
    t = Q(k, 2**k)
    assert t < y < Q(k - 1, 2**(k - 1))
    auxiliary.append(4**k * (y - t))
    assert auxiliary[-1] > Q(2, 3)
    translation += scale / 2**k
    scale /= 4
    y = 4 * (y - t)
    values.append(y)
assert y == Q(11, 630)
print("40320 * heights =", [str(40320 * v) for v in values])
print("min Phi =", min(auxiliary))
print("left affine map: translation =", translation, "scale =", scale)
assert [v * 40320 for v in values] == [2816, 2444, 956, 989, 1121, 1649, 1556, 1184, 1901, 2564, 1436, 704]
assert min(auxiliary) == Q(30592, 315)
assert translation == Q(2665785, 2**28) and scale == 4 * Q(1, 4**12)
