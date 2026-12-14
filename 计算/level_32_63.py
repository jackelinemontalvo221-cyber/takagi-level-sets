"""Full binary description of the classical Takagi level set L(32/63).

The state (d, v) means T(t) + d*t = v/63 for the unread binary tail t.
No bound on the search depth or on abs(d) is assumed. The feasible range
below is exact. Run with Python 3 next to knuth_32_63.py.
"""
from collections import Counter
from fractions import Fraction

from knuth_32_63 import exact_takagi

Q = 63
ROOT = (0, 32)
TARGET = Fraction(32, Q)
EXIT = (6, 8)
REFLECTED_EXIT = (-6, -370)


def children(state):
    d, v = state
    for bit, candidate in (
        ("0", (d + 1, 2 * v)),
        ("1", (d - 1, 2 * v - Q * (d + 1))),
    ):
        e, w = candidate
        below_maximum = (w - Q * max(0, e)) * (1 << abs(e)) <= 42
        if Q * min(0, e) <= w and below_maximum:
            yield bit, candidate


def reachable_graph():
    pending = [ROOT]
    graph = {}
    while pending:
        state = pending.pop()
        if state not in graph:
            graph[state] = dict(children(state))
            pending.extend(graph[state].values())
    return graph


def first_returns_and_exits(graph):
    leaves = {}
    pending = [(ROOT, "", frozenset())]
    while pending:
        state, word, path = pending.pop()
        if word and state in (ROOT, EXIT, REFLECTED_EXIT):
            leaves[word] = state
            continue
        # A cycle before a stopping state would invalidate the proposed code.
        assert state not in path and graph[state]
        for bit, successor in graph[state].items():
            pending.append((successor, word + bit, path | {state}))
    return leaves


def forced_tail(graph, state):
    visits = {}
    bits = []
    while state not in visits:
        visits[state] = len(bits)
        assert len(graph[state]) == 1
        bit, state = next(iter(graph[state].items()))
        bits.append(bit)
    start = visits[state]
    return "".join(bits[:start]), "".join(bits[start:])


def prefix_value(word, tail):
    return (int(word, 2) + tail) / (1 << len(word))


def complement(bits):
    return bits.translate(str.maketrans("01", "10"))


def main():
    graph = reachable_graph()
    assert len(graph) == 171
    assert Counter(map(len, graph.values())) == {1: 162, 2: 9}
    assert max(abs(d) for d, v in graph) == 37
    leaves = first_returns_and_exits(graph)
    returns = sorted((w for w, end in leaves.items() if end == ROOT), key=lambda w: (len(w), w))
    short = "001011"
    left, right = "0011", "00000101011111"
    expected = {short, complement(short)}
    expected.update(p + t for p in (left, complement(left)) for t in (right, complement(right)))
    assert set(returns) == expected
    assert not any(b.startswith(a) for a in leaves for b in leaves if a != b)
    print("Reachable graph: 171 states, 180 edges. Return words:", ", ".join(returns))

    exits = {w: st for w, st in leaves.items() if st != ROOT}
    expected_exits = {}
    for p, suffix in [("01", "00000001"), ("0011", "000001011000")]:
        for head in (p, complement(p)):
            expected_exits[head + suffix] = EXIT
            expected_exits[head + complement(suffix)] = REFLECTED_EXIT
    assert exits == expected_exits
    pre, period = forced_tail(graph, EXIT)
    assert (len(pre), len(period)) == (40, 18)
    assert forced_tail(graph, REFLECTED_EXIT) == (complement(pre), complement(period))
    tail = prefix_value(pre, Fraction(int(period, 2), (1 << len(period)) - 1))
    assert tail == Fraction(402164488191709, 41175610948583424)
    assert exact_takagi(tail) + 6 * tail == Fraction(8, Q)
    print("Forced tail in (6,8):", pre, "then periodic", period, "=", tail)

    seeds = set()
    for word, state in sorted(exits.items(), key=lambda row: (len(row[0]), row[0])):
        seed = prefix_value(word, tail if state == EXIT else 1 - tail)
        assert exact_takagi(seed) == TARGET
        seeds.add(seed)
        print(f"Exit {word} -> {state}: {seed}")
    a = Fraction(31581291433075294499, 42163825611349426176)
    b = Fraction(2188895075862206628131, 2698484839126363275264)
    representatives = {a, a - Fraction(1, 4), b, b - Fraction(9, 16)}
    assert len(seeds) == 8 and seeds == representatives | {1 - z for z in representatives}

    # The bisection only approximates the root of the proved dimension equation.
    lower, upper = 0.0, 1.0
    for _ in range(60):
        middle = (lower + upper) / 2
        if sum(2 ** (-len(w) * middle) for w in returns) > 1:
            lower = middle
        else:
            upper = middle
    print(f"Hausdorff dimension: {(lower + upper) / 2:.12f}")


if __name__ == "__main__":
    main()
