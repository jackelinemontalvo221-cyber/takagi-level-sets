"""Audit pieces of the infinite-concatenation proof. Python >= 3.10, no packages.

Reads the actual five short words from full-dimension-reviewed.tex.
Signed states are never reflected mid-word. A counterfactual pruning pass
shows where the two genuine exits would be lost. The middle of the long
block is checked over affine forms, without expanding its enormous words.
The all-scale and compactness arguments are proofs in the companion note.
"""
from collections import Counter
from fractions import Fraction
from pathlib import Path
import re

A, B = (2, 1), (6, 5)
TEX = Path(__file__).resolve().parents[1] / "output/pdf/full-dimension-reviewed.tex"
WORDS = dict(re.findall(r"\$([CURSX])\$&\\bword\{([01]+)\}", TEX.read_text(encoding="utf-8")))
EXPECT = {
    "C": ((A, [A, B, B]), (B, [B])),
    "U": ((A, [(10, 1)]), (B, [(24, 3)])),
    "R": (((10, 5), [A]), ((24, 11), [B])),
    "S": ((A, [A]), (B, [A])),
    "X": ((A, [B]), (B, [A])),
}


def signed_edges(initial, word, force_interior=False):
    paths = [("", initial)]
    for bit in map(int, word):
        out = []
        for w, (d, k) in paths:
            for a in (0, 1):
                e = d + 1 - 2*a
                h = 2*k + bit - (d+1)*a
                # F_e = h + remaining fraction, with the latter in (0,1).
                # The upper endpoint equality is retained, even for e = 0.
                if min(0, e) <= h <= max(0, e):
                    if not force_interior or 0 <= h < e:
                        out.append((w+str(a), (e, h)))
        paths = out
    return paths


def normalize(state):
    d, k = state
    assert min(d, 0) <= k < max(d, 0)
    return abs(d), k - min(d, 0)


def check_short():
    assert set(WORDS) == set(EXPECT)
    assert sum(len(WORDS[c]) for c in "CUR") == 72
    for label in "CURSX":
        for state, expected in EXPECT[label]:
            paths = signed_edges(state, WORDS[label])
            assert Counter(normalize(s) for w, s in paths) == Counter(expected)
            print(label, state, "=>", paths)
    c = WORDS["C"]
    before = signed_edges(A, c)
    exits = [(w, s) for w, s in before if normalize(s) == B]
    assert [s for w, s in exits] == [(6, 5), (-6, -1)]
    assert all(w.startswith("0111") for w, s in exits)
    assert [dict(signed_edges(A, c[:j]))["0111"[:j]] for j in range(5)] == [
        A, (3, 3), (2, 2), (1, 1), (0, 0)]
    assert signed_edges(A, c, True) == [(w, s) for w, s in before if normalize(s) == A]
    print("False pruning at C(A): both exits lost, as predicted.")
    # No normalization even BETWEEN short words. Sample the prefaces directly.
    for j in (0, 1, 2, 4, 8, 16, 32):
        for suffix, want in [("S", [A]*(2*j+1)), ("X", [A]*(2*j)+[B])]:
            seq = c*j + WORDS[suffix]
            got = signed_edges(A, seq)
            assert Counter(normalize(s) for _, s in got) == Counter(want)
            assert len(set(w for w, _ in got)) == len(got)
    print("Signed prefaces through selected j <= 32: OK")


def step(s, b, c):
    d, e, g = s
    return d+1-2*b, e+1-2*c, 2*g-(e+1)*c+(d+1)*b


def run(s, w, v):
    for b, c in zip(w, v, strict=True):
        s = step(s, int(b), int(c))
    return s


def identities(L, X):
    # X represents 2**(L-9). L and X are independent formal variables.
    # Each side of EACH equality below is affine in L,X. Testing the
    # three non-collinear points below is exact coefficient comparison.
    D = 32768*X-64
    p = D-L-12
    assert run((L, L+14, 2), "001", "001") == (L+1, L+15, 2)
    assert run((L, L+14, 6), "011", "011") == (L-1, L+13, 6)
    d, e = 10+p, 24+p
    P = 55*128*X+4
    # Both read P, with slope difference 14 throughout.
    gap = 2*65536*X-14*P
    s = (d+L-5, e+L-5, gap)
    assert run(s, "0"*7, "1"*7) == (D, D, 64)
    # Same arbitrary balanced W of length L-2, then the two final bits.
    assert run((D, D, 64*128*X), "01", "10") == (D, D, 64)
    # Common Q of length L-9, then the two final strings.
    out = run((D+65, D+65, 64*X), "0"+"1"*8, "1"+"0"*8)
    assert out == (D+58, D+72, 6)
    assert (out[0]-(D+48), out[1]-(D+48), out[2]) == (10, 24, 6)
    overhead = 72+3*p+(L+14)+L+3*(D+48)
    assert overhead == 6*D-L+194


def schedule():
    # Finite checks of the all-i formulas, without materializing a full block.
    T = 0
    for i in range(1, 513):
        L = 72+2*i
        D = 64*(2**L-1)
        N = (L+6)*D+194-L
        M = (L+8)*(4*D+192)+192-L
        assert 5*N-M == (L-2)*D-196*L-758 > 0
        P = 55*2**(L-2)+4
        assert P.bit_count() == 6 and (P+1)*8 < 2**(L+7)
        assert D-2*L-20 > 2*(L+14)
        assert Fraction(D-L-2, 56) > Fraction(2, 3)
        if i > 1:
            assert T > (i-1)*N
        for offset in (1, N-1, N, N+1, 5*i*N-1, 5*i*N):
            q, v = divmod(offset, N)
            assert q <= 5*i and T+q*N == T+offset-v
            assert (i-1)*v < T+offset
        T += 5*i*N
    print("512 groups, 3072 truncations, all exact integers: OK")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Do not run with -O.")
    check_short()
    for length, power in ((0, 0), (1, 0), (0, 1)):
        identities(length, power)
    print("Affine identities for arbitrary L, X: OK")
    schedule()
