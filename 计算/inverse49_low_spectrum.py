"""Exact spectrum of small heights p/(r*2**h), 0 < p < r*h, r=49,225,961.

The finite proof of the upper bounds uses a backward graph cut only at
explicit affine lines. It needs no bound on forward excursions. The
attainment tests use short forward prefixes and exact modular arithmetic.
Run next to exact_odd_counts.py with Python 3.10+; use -B to skip bytecode.
"""

from collections import defaultdict, deque
from functools import cache
from math import gcd, lcm

from exact_odd_counts import branches, branch_value
from rational_level_graph import children


INFINITE = "continuum"
# Each row lists the cyclic sequence of a,c for lines (d,a*d+c).
# The forward map follows the row in order, returning to the start.
CYCLES = {
    49: [[(42, 22), (35, 30), (21, 32)]],
    225: [[(210, 62), (195, 94), (165, 128), (105, 136)]],
    961: [
        [(930, 158), (899, 254), (837, 384), (713, 520), (465, 544)],
        [(868, 344), (775, 502), (589, 632), (217, 520), (434, 606)],
        [(806, 470), (651, 630), (341, 640), (682, 598), (403, 638)],
    ],
}
# A finite backward certificate bounds every larger starting slope.
EXPECTED = {
    49: (123, 10, {(5, 232): INFINITE}, {1: {INFINITE}}),
    225: (397, 12, {(7, 1459): INFINITE, (7, 1532): 5}, {1: {5}, 2: {INFINITE}}),
    961: (
        6436, 26,
        {(9, 7724): 37, (9, 7917): 5, (9, 8156): 197,
         (9, 8345): 9, (9, 8528): 197},
        {3: {5, 9, 197}, 5: {37}},
    ),
}


@cache
def orbit(r, residue):
    assert gcd(r, residue) == 1
    t = residue * 4 % r
    least = residue
    while t != residue:
        least = min(least, t)
        t = t * 4 % r
    return least


def phase(r, d, v):
    return orbit(r, (v * pow(2, -d, r)) % r)


def reverse_candidates(r, d, v):
    if d > 0 and v % 2 == 0:
        yield d - 1, v // 2
    if (v + d) % 2 == 0:
        yield d + 1, (v + r * (d + 2)) // 2


def seed_values(r):
    # Check that the imported list contains all nonnegative forks
    # independently by computing both feasible children.
    seeds = {s: branch_value(r, *s) for s in branches(r) if s[0] >= 0}
    forks = set()
    for d in range(r.bit_length() + 1):
        for v in range(1, r*d + 2*r//3 + 1):
            if gcd(r, v) == 1 and len(list(children((d, v), r))) == 2:
                forks.add((d, v))
    assert set(seeds) == forks
    return seeds


def reverse_certificate(r, seeds):
    cutoff = max(d for d, _ in seeds) + 1
    lines = {pair for cycle in CYCLES[r] for pair in cycle}
    pending = deque(seeds)
    labels = dict(seeds)
    gates = {}
    while pending:
        d, v = pending.popleft()
        if d >= cutoff and any(a*d + c == v for a, c in lines):
            gates[d, v] = labels[d, v]
            continue
        for t in reverse_candidates(r, d, v):
            if t in seeds:
                continue
            if t in labels:
                assert labels[t] == labels[d, v]
                continue
            labels[t] = labels[d, v]
            pending.append(t)
    by_phase = defaultdict(set)
    for (d, v), value in gates.items():
        by_phase[phase(r, d, v)].add(value)
    highest = max(d for d, v in labels)
    assert (len(labels), highest, gates, by_phase) == EXPECTED[r]
    phases = {orbit(r, j) for j in range(1, r) if gcd(r, j) == 1}
    assert phases - by_phase.keys()
    print(r, "seeds", len(seeds), "size", len(labels), "highest", highest,
          "gates", sorted(gates.items()), "singletons", sorted(phases - by_phase.keys()))
    print("top layer", sorted((v, m) for (d, v), m in labels.items() if d == highest))
    return cutoff, highest


def first_fork(r, seeds, state):
    seen = set()
    while state not in seeds:
        assert state not in seen and state[0] >= 0
        seen.add(state)
        ((_, state),) = children(state, r)
    return seeds[state]


def certified_lines(r, seeds, cutoff):
    lines = []
    for cycle in CYCLES[r]:
        delta = 0
        for (a, c), (a_next, c_next) in zip(cycle, cycle[1:] + cycle[:1]):
            bit = int(2*a > r)
            step = 1 - 2*bit
            assert 0 < a < r and gcd(c, r) == 1 and (a*a) % r == 0
            assert a_next == 2*a - bit*r
            assert c_next + a_next*step == 2*c - bit*r
            delta -= step
        assert delta > 0
        minimum = cutoff + len(cycle)
        for a, c in cycle:
            assert (r-a)*minimum > c
            by_class = {}
            for d in range(minimum, minimum + delta):
                by_class[d % delta] = first_fork(r, seeds, (d, a*d + c))
            print("line", a, c, "classes", sorted(by_class.items()))
            lines.append((a, c, minimum, by_class))
    return lines


def prefixes(length):
    # k = encoded word, A = scaled left-endpoint height, d = final surplus.
    states = [(0, 0, 0)]
    for _ in range(length):
        states = [(2*k+b, 2*A+b*(d+1), d+1-2*b)
                  for k, A, d in states for b in (0,1)]
    return states

def attainment(r, lines, first_h, maximum_length):
    # Every extension congruence on h modulo M is refined into two
    # congruences modulo 2*M. Each uncovered pair (height residue, label)
    # represents a missing certificate, not a proof of absence.
    base = lcm(*(len(by_class) for _, _, _, by_class in lines))
    modulus = base
    holes = {value: set(range(base)) for values in EXPECTED[r][3].values()
             for value in values}
    for n in range(maximum_length+1):
        for values in holes.values():
            values.update([j + modulus for j in values])
        modulus *= 2
        if first_h - n < min(line[2] for line in lines):
            raise ValueError("Height guard too small")
        for k, A, d in prefixes(n):
            for a, c, minimum, by_class in lines:
                assert first_h + d >= minimum
                # 2**n * p = X*h + Y. It is odd after division iff
                # X*h + Y == 2**n (mod 2**(n+1)).
                X = k*r + a
                Y = A*r + d*a + c
                assert gcd(r, Y) == 1
                assert 0 < X < (r << n)
                assert 0 < X*first_h + Y < (r*first_h << n)
                g = gcd(X, 2 << n)
                if ((1 << n) - Y) % g:
                    continue
                unit = (2 << n) // g
                start = (((1 << n)-Y)//g * pow(X//g, -1, unit)) % unit
                for j in range(start, modulus, unit):
                    value = by_class[(j+d) % len(by_class)]
                    holes[value].discard(j)
        if n in (2, maximum_length):
            print("prefix length", n, "starting h", first_h, "modulus", modulus,
                  "missing classes", {k:len(s) for k,s in holes.items()})
        if n == 2:
            if r == 961:
                assert holes == {5: {0,12}, 9: {8,20}, 37:set(), 197:set()}
            else:
                assert not any(holes.values())
    if r == 961 and maximum_length == 16:
        assert modulus == 393216 and len(holes[5]) == len(holes[9]) == 409
        assert not holes[5] & holes[9]


def main():
    for r in CYCLES:
        seeds = seed_values(r)
        cutoff, highest = reverse_certificate(r, seeds)
        lines = certified_lines(r, seeds, cutoff)
        attainment(r, lines, highest+1, 2)
        if r == 961:
            attainment(r, lines, 30, 16)


if __name__ == "__main__":
    main()
