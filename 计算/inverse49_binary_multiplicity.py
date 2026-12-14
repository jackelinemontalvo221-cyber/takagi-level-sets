"""Finite transfer and denominator checks for prescribed numbers of limit points.

Run with assertions enabled.  The vertical transfer routine is imported from
the earlier, linear-length certificate and retains endpoint boxes.
"""

from fractions import Fraction
from math import gcd

from inverse49_period_multiplicity import O, A, B, C, T, move


X = (4, 1)
Z = "0001110001"
G = "111101111111"
H = ("1000010011111111010101", "10000100010010110101111101")


def code(m):
    assert m >= 1
    digits = bin(m)[3:][::-1]
    return "".join(H[int(bit)] for bit in digits) + T


def numerator_tail(m):
    return Z + G + code(m)


def transfer_count(m):
    return (1 << m.bit_length()) - 1 - m


def period(core, m):
    return core + numerator_tail(m)


def height(core, m, h):
    """Read the exact preperiod, then the rotated period."""
    assert h >= 0
    if h % 2:
        front = "01" * (h // 2) + "0"
        tail = "1" + code(m) + core + Z + G[:-1]
    else:
        front = "01" * (h // 2)
        tail = "01" + G + code(m) + core + Z[:-2]
    u = int(tail, 2)
    q0 = (1 << len(tail)) - 1
    assert len(front) == h
    assert not front or front[-1] != tail[-1]
    return Fraction(int("0" + front, 2) * q0 + u, q0 << h)


def short_core(m, limit=40):
    for t in range(limit + 1):
        core = C + "10111101" * t
        w = period(core, m)
        q = (1 << len(w)) - 1
        if gcd(int(w, 2), q) == 1:
            return core
    return None


def signed_check(y):
    """Count limit points independently with the signed equation graph."""
    from rational_level_graph import build_graph, components
    nodes, edges, open_edges = build_graph(y.numerator, y.denominator)
    assert not open_edges
    labels, groups = components(edges)
    derived = [0] * len(groups)
    for i in reversed(range(len(groups))):
        outside = []
        internal = 0
        for vertex in groups[i]:
            row = [labels[j] for _, j in edges[vertex]]
            assert row.count(i) <= 1
            internal += row.count(i)
            outside.extend(target for target in row if target != i)
        assert all(target > i for target in outside)
        if internal:
            assert internal == len(groups[i])
            assert all(derived[target] == 0 for target in outside)
            derived[i] = int(bool(outside))
        else:
            assert len(groups[i]) == 1
            derived[i] = sum(derived[target] for target in outside)
    return len(nodes), derived[labels[0]]


def verify():
    assert move(A, C) == {A: 1, B: 2}
    assert move(B, C) == {B: 1}
    for j, gate in enumerate(H):
        assert move(A, gate) == {A: 2, (B if j else X): 1}
        assert move(B, gate) == {B: 1}
        assert move(X, gate) == {X: 1}
    assert move(A, T) == move(B, T) == {A: 1}
    assert move(X, T) == {B: 1}
    assert move(A, Z) == {(6, 3): 1}
    assert move(B, Z) == {(6, 1): 1}
    assert move((6, 3), G) == {B: 1}
    assert move((6, 1), G) == {X: 1}
    assert move(A, G) == {A: 1}
    assert move(O, "01") == {A: 2}
    assert move(A, "01") == {A: 1}

    tests = [*range(1, 257), (1 << 64) - 1, (1 << 128) + 7]
    for m in tests:
        v = code(m)
        c = transfer_count(m)
        expected = {A: m, B: c} if c else {A: m}
        assert move(A, v) == expected
        assert move(B, v) == {A: 1}
        assert move(X, v) == {B: 1}
        for state in (A, B):
            assert move(state, Z + G + v) == {state: 1}
        assert len(Z + G + v) <= 28 + 26 * (m.bit_length() - 1)
        w = period(C, m)
        d = (1 << len(w)) - 1
        q = d // gcd(d, int(w, 2))
        for h in range(17):
            y = height(C, m, h)
            assert y.denominator == q << h
            if h % 2:
                entry = "01" * ((h + 1) // 2)
            else:
                entry = "01" * (h // 2 + 1) + G
            assert move(O, entry) == {A: 2}
    print("Checked all finite transfer rows and", len(tests) * 17,
          "denominator tests.")
    for m in (2, 3, 5, 37):
        core = short_core(m)
        assert core is not None
        if core:
            w = period(core, m)
            assert len(core) == len(C)
            checks = [signed_check(height(core, m, h)) for h in range(17)]
            assert all(count == 2 * m for _, count in checks)
            print("signed graphs h=0,1,2:", checks[:3])
            print("m =", m, "padding blocks =", (len(core) - len(C)) // 8,
                  "n =", len(w), "y(0) =", height(core, m, 0),
                  "y(1) =", height(core, m, 1))


if __name__ == "__main__":
    verify()
