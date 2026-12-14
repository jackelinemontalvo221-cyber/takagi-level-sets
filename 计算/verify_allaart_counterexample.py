"""Reproduce the real-height and Borel tests, Python 3.10+, no packages.

There are two independent finite-word verifiers (signed recurrence and
dyadic tent endpoints). The finite graph routine is NOT a termination
test for infinite chains. Run with assertions enabled.
"""
from collections import Counter
from fractions import Fraction
from itertools import combinations

A, B, D = (2, 1), (6, 5), (4, 1)
P = "10000100000101111111100111"
Q = "10011111110110000100011101"
H = "0101"
J = "011000011111100111"
W = "10000100111111111011111111"
Z = "1011010111"
Y = "01"
C = "100001100111111101"
S = "1111"
X = "10011101"
U = "101000101000001000100000011101"
R = "000111111111111111110101"
L, M = (10, 1), (24, 3)
G, K = (10, 5), (24, 11)

# Entry (state, first hit) where 0 means no hit. Assert the entire list
# of zero times, including the absence of a second hit.
TABLE = [
    ("P", P, {A: [(A, 0), (B, 4), (B, 4)], B: [(D, 0)], D: [(D, 0)]}),
    ("Q", Q, {A: [(A, 0)], B: [(B, 16), (B, 16), (D, 0)], D: [(D, 0)]}),
    ("H", H, {A: [(A, 0)], B: [(B, 0)], D: [(D, 0)]}),
    ("J", J, {A: [(A, 0), (D, 6), (D, 6)], B: [(B, 0)], D: [(D, 0)]}),
    ("W", W, {A: [(A, 0), (A, 4), (A, 4)], B: [(B, 0)], D: [(D, 0)]}),
    ("Z", Z, {A: [(A, 0)], B: [(D, 0)], D: [(D, 0)]}),
    ("Y", Y, {A: [(A, 0)], B: [(D, 0)], D: [(B, 0)]}),
    ("C", C, {A: [(A, 0), (B, 4), (B, 4)], B: [(B, 0)]}),
    ("S", S, {A: [(A, 0)], B: [(A, 0)]}),
    ("X", X, {A: [(B, 0)], B: [(A, 0)]}),
    ("U", U, {A: [(L, 0)], B: [(M, 0)]}),
    ("R", R, {G: [(A, 0)], K: [(B, 0)]}),
]


def tent(n, i):
    """2**n times T(i/2**n)."""
    return sum(min(i % (1 << t), (-i) % (1 << t)) for t in range(1, n+1))


def endpoints(word, start):
    d, k = start
    states = {0: (d, k)}
    for j in range(1, len(word)+1):
        h = (k << j) + int(word[:j], 2)
        out = {}
        for a in states:
            for i in (2*a, 2*a+1):
                l = tent(j, i)+d*i
                r = tent(j, i+1)+d*(i+1)
                if min(l, r) <= h <= max(l, r):
                    out[i] = (r-l, h-l)
        states = out
    return states


def signed(word, start):
    states = {0: start}
    for z in map(int, word):
        out = {}
        for i, (d, k) in states.items():
            for a in (0, 1):
                e, h = d+1-2*a, 2*k+z-(d+1)*a
                if min(0, e) <= h <= max(0, e):
                    out[2*i+a] = e, h
        states = out
    return states


def hits(d, n, i):
    return tuple(t for t in range(1, n+1)
                 if d+t-2*(i >> (n-t)).bit_count() == 0)


def verify():
    total = 0
    for name, word, entries in TABLE:
        for start, expected in entries.items():
            got = signed(word, start)
            assert got == endpoints(word, start)
            check = []
            for i, (e, h) in got.items():
                assert min(0, e) <= h < max(0, e)
                norm = (abs(e), h-min(0, e))
                ret = hits(start[0], len(word), i)
                check.append((norm, ret))
                if name in ("P", "Q"):
                    print(name, start, format(i, f"0{len(word)}b"), (e,h), ret)
            assert Counter(check) == Counter((s, (j,) if j else ()) for s, j in expected)
            total += 1
    print("Matched rows including zero times:", total)
    assert len(P) == len(Q) == 26 and len(Z)+2*len(Y)+len(P)-len(C) == 22
    for i in range(1, 257):
        ell = 72+2*i
        d = 64*(2**ell-1)
        n = (ell+6)*d+194-ell
        n1 = (ell+8)*(4*d+192)+192-ell
        size = n+22+26*i
        assert 5*size-(n1+22+26*(i+1)) == 5*n-n1+62+104*i > 0


def tables(depth):
    """Universal finite tables M_n(c). Cost exponential in depth."""
    result = []
    for n in range(depth+1):
        row = Counter()
        for ones in combinations(range(2*n), n):
            i = sum(1 << j for j in ones)
            row[tent(2*n, i)] += 1
        result.append(row)
    return result


def graph(y, rows):
    """Induced graph ONLY through len(rows)-1. Use an exact Fraction."""
    assert 0 <= y <= Fraction(2, 3) and isinstance(y, Fraction)
    a, vertices, edges = [], [], []
    for n, row in enumerate(rows):
        v = y*4**n
        a.append(int(v))
        if v-a[n] <= Fraction(2, 3) and row[a[n]]:
            edges.extend((m,n) for m in vertices if rows[n-m][a[n]-4**(n-m)*a[m]])
            vertices.append(n)
    return vertices, edges


def check_graph():
    # Compare the predicted finite edges with actual returns on full prefixes.
    rows = tables(8)
    for den in (8, 21, 32, 45, 63, 315):
        for num in range(2*den//3+1):
            y = Fraction(num, den)
            v, e = graph(y, rows)
            vv, ee = {0}, set()
            for n in range(1,len(rows)):
                tail = y*4**n
                if not rows[n][int(tail)] or tail-int(tail)>Fraction(2,3):
                    continue
                count = 0
                for i in range(4**n):
                    if i.bit_count()!=n or tent(2*n, i)!=int(tail):
                        continue
                    count += 1
                    vv.add(n)
                    ee.add((0,n))
                    for j in hits(0, 2*n, i):
                        if j<2*n:
                            ee.add((j//2,n))
                assert count == rows[n][int(tail)]
            assert vv == set(v) and set(e) == ee
    print("Finite graph vs explicit balanced prefixes: OK")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run without -O.")
    verify()
    check_graph()

SIX = [A, B, D, (8,3), (10,7), (12,5)]
OPS = {
"a": "100110011111011001110101",
"b": "0110111111111011100111110101",
"j": "100001111010111111111011100111110101",
"q": "1000010100111100101111011001110101",
"z": "0111111101",
}

# Entry r lists the endpoint labels for sources 0 through 5.
EXPECTED = {"a":("1","0","2","4","3","5"), "b":("2","1","3","0","5","4"),
 "j":("233","3","0","1","4","5"), "q":("001","2","3","1","5","4"),
 "z":("0","1","0","3","2","5")}
def six_check():
    for name, word in OPS.items():
        outputs = []
        for start in SIX:
            got = signed(word, start)
            assert got == endpoints(word, start)
            row = []
            for i, (e, h) in got.items():
                assert min(0,e) <= h < max(0,e)
                row.append(str(SIX.index((abs(e), h-min(0,e)))))
            outputs.append("".join(sorted(row)))
        assert tuple(outputs) == EXPECTED[name]
        print(name, outputs)
    # Compose the two permutations and enumerate the subgroup exactly.
    perms = [tuple(map(int, EXPECTED[c])) for c in "ab"]
    queue = [tuple(range(6))]
    seen = set(queue)
    for current in queue:
        for p in perms:
            new = tuple(p[i] for i in current)
            if new not in seen:
                queue.append(new)
                seen.add(new)
    assert len(seen) == 720
    print("Six-state words: 30 rows, permutation group size:", len(seen))


if __name__ == "__main__":
    six_check()
