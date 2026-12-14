"""Exact forward certificates for the positive Takagi states and maxima at odd part 49.

Run with Python 3. No external dependencies. All cardinalities except the
continuum sentinel are integers. All coordinates and comparisons are integral.
"""
from collections import deque
from functools import lru_cache

Q = 49
INF = "continuum"
SPLITS = {(2, 74): INF, (2, 75): 3, (3, 99): 9, (4, 123): 9}
POSITIVE_CACHE = {}


def plus(*terms):
    return INF if INF in terms else sum(terms)


def inside(d, v):
    return d > 0 and 0 < v < Q*d and v % 7 != 0


def move(d, v):
    z = 2*v - Q*(d+1)
    return (d+1, 2*v) if z < 0 else (d-1, z)


def branch(d, v):
    z = 2*v - Q*(d+1)
    return 0 < z and 3*(1 << (d+1))*z <= 2*Q


def drift(d, v):
    # Rotations of 0.(001) = 1/7. The following high-slope lines map to
    # one another; after three digits the slope grows by one.
    return d >= 8 and v in (7*d+22, 14*d+30, 28*d+32)


def first_gate(d, v):
    seen = set()
    while (d, v) not in seen:
        assert inside(d, v)
        if branch(d, v):
            return d, v
        if drift(d, v):
            break
        seen.add((d, v))
        d, v = move(d, v)
    return None


def verify_splits():
    assert (3 << 6) > 2*Q
    gates = {(d, v) for d in range(1, 5) for v in range(1, Q*d)
             if inside(d, v) and branch(d, v)}
    assert gates == set(SPLITS)
    # N(22/49)=N(24/49)=2. Doubling the N(22/49) value twice via (2)
    # gives N(30/49)=4 and N(32/49)=8.
    assert first_gate(2, 88) is None and first_gate(2, 96) is None
    assert 4*30-2*Q == 22 and 4*32-2*Q == 30 and 4*22 > 2*Q//3
    # The uncountable side contains N(8/49). This balanced return word
    # has scaled Takagi height 8*(2^42-1)/49.
    word = "00" + "001000001101011000011011011011011011" + "0111"
    k = int(word, 2)
    assert len(word) == 42 and word.count("1") == 21
    height = sum(min(k % (1 << j), (1 << j) - k % (1 << j))
                 for j in range(1, 43))
    assert Q*height == 8*((1 << 42)-1)
    for (d, v), count in SPLITS.items():
        z = (2*v-Q*(d+1)) << (d+1)
        assert first_gate(2*d, z) is None
        side = {8: INF, 24: 2, 32: 8}[z]
        assert plus(1, side) == count
    print("verified the four branching states and N(8/49), N(22/49), N(24/49), N(32/49)")


def ancestors(seed):
    visited = {seed}
    queue = deque([seed])
    while queue:
        d, v = queue.popleft()
        for e, w in ((d-1, v), (d+1, v+Q*(d+2))):
            if w % 2 or not inside(e, w//2):
                continue
            parent = e, w//2
            assert move(*parent) == (d, v)
            if parent not in visited:
                visited.add(parent)
                queue.append(parent)
    return visited


def verify_trees():
    for start, expected in [((2, 75), (1, 2)), ((3, 99), (47, 10)), ((4, 123), (1, 4))]:
        tree = ancestors(start)
        assert (len(tree), max(d for d, _ in tree)) == expected
        assert all(first_gate(d, v) == start for d, v in tree)
        print("state, inverse tree size, maximum slope:", start, *expected)
    assert first_gate(10, 485) == (3, 99)


def positive_count(d, v):
    path = set()
    while (d, v) not in path:
        assert inside(d, v)
        if (d, v) in POSITIVE_CACHE:
            value = POSITIVE_CACHE[d, v]
            break
        if (d, v) in SPLITS:
            value = SPLITS[d, v]
            break
        if drift(d, v):
            value = 1
            break
        path.add((d, v))
        d, v = move(d, v)
    else:
        value = 1
    for state in path:
        POSITIVE_CACHE[state] = value
    return value


@lru_cache(None)
def pure_root(v):
    assert 0 < v <= 2*Q//3 and v % 7
    if 2*v < Q:
        count = positive_count(2, 4*v)
    else:
        count = series(4*v-2*Q, 0)
    return plus(count, count)


@lru_cache(None)
def count(d, v, h):
    """Exact I_d(v/(49*2^h)); at h>0, v is odd."""
    q = Q << h
    assert d >= 0 and v > 0 and v % 7 and (h == 0 or v % 2)
    if d == 0:
        if 3*v > 2*q:
            return 0
        if h == 0:
            return pure_root(v)
        value = count(1, v, h-1)
        return plus(value, value)
    if v > q*d:
        z = v-q*d
        if d <= h:
            return series(z, h-d)
        return series(z << (d-h), 0)
    if h == 0:
        return positive_count(d, v)
    z = v-(q//2)*(d+1)
    if z < 0:
        return count(d+1, v, h-1)
    ordinary = count(d-1, z, h-1)
    if 3*(1 << (d+1))*z > q:
        return ordinary
    return plus(ordinary, count(d+1, v, h-1))


def series(v, h):
    result = 0
    while 3*v <= 2*(Q << h):
        result = plus(result, count(0, v, h))
        v <<= max(0, 2-h)
        h = max(0, h-2)
    return result


def maxima(records):
    largest = max(value for value, _ in records if value != INF)
    return largest, [v for value, v in records if value == largest]


def verify_extrema():
    # U includes even numerators, unlike the P_0 used in the induction.
    unscaled = [(series(v, 0), v) for v in range(1, 33) if v % 7]
    assert maxima(unscaled) == (22, [1])
    assert [count(0, v, 0) for v in (1, 4, 16, 26)] == [2, 2, 18, 8]
    assert count(0, 13, 1) == 2
    # The simultaneous proof uses h<=6 for QR and h<=10 for non-QR.
    qr_m = [(18, [11, 15, 16]), (40, [51]), (44, [99])]
    qr_s = [(22, [1]), (40, [51]), (44, [99])]
    nr_m = [(16, [31]), (4, [55, 59, 61]), (32, [129]), (20, [209])]
    nr_s = [(16, [31]), (10, [13]), (32, [129]), (20, [209])]
    for residues, m_values, s_values, limit in [
        ((1, 2, 4), qr_m, qr_s, 6), ((3, 5, 6), nr_m, nr_s, 10)
    ]:
        for h in range(limit+1):
            if h >= len(m_values):
                amount, points = s_values[h-2]
                lifted = 2*amount, [(Q << (h-1)) + p for p in points]
                s_values.append(lifted)
                m_values.append(lifted)
            numerators = [v for v in range(1, (2*Q << h)//3+1, 2 if h else 1)
                          if v % 7 in residues]
            ordinary = [(count(0, v, h), v) for v in numerators]
            totals = [(series(v, h), v) for v in numerators if v % 2]
            assert maxima(ordinary) == m_values[h]
            assert maxima(totals) == s_values[h]
            if 3 in residues:
                assert all(value != INF for value, v in ordinary)
            print("residues, h, M, P (each with complete maximizers):",
                  residues, h, maxima(ordinary), maxima(totals))
        assert all(entry[0] > 3*(9+22) for entry in s_values[-2:])


if __name__ == "__main__":
    verify_splits()
    verify_trees()
    verify_extrema()
