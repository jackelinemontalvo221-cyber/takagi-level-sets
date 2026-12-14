"""Independent audit of Theorem 1. Python 3.10+, use with assertions enabled.

No imports from the research scripts. Use integer endpoint values of the
original tent sum on binary intervals, retaining the *signed* slope.
Finite checks do not replace the variable-length argument in the proof.
"""
from collections import Counter
from fractions import Fraction as F
from math import comb

A, B = (2, 1), (6, 5)
ROWS = [
    ('C', '100001100111111101', [(A, [A, B, B]), (B, [B])]),
    ('U', '101000101000001000100000011101', [(A, [(10, 1)]), (B, [(24, 3)])]),
    ('R', '000111111111111111110101', [((10, 5), [A]), ((24, 11), [B])]),
    ('S', '1111', [(A, [A]), (B, [A])]),
    ('X', '10011101', [(A, [B]), (B, [A])]),
]


def tent(n, i):
    """Exactly 2**n times T(i/2**n), also at i=2**n."""
    s = 0
    for j in range(1, n + 1):
        p = 1 << j
        r = i % p
        s += min(r, p - r)
    return s


def cylinder(d, n, i):
    left = tent(n, i) + d * i
    right = tent(n, i + 1) + d * (i + 1)
    slope = right - left
    assert slope == d + n - 2 * i.bit_count()
    return left, right


def signed_row(initial, word):
    d, k = initial
    keep = [0]
    trials = 0
    for n in range(1, len(word) + 1):
        target = (k << n) + int(word[:n], 2)
        kept = []
        for parent in keep:
            for i in (2 * parent, 2 * parent + 1):
                trials += 1
                lo, hi = sorted(cylinder(d, n, i))
                # T(t) is nonnegative and <=2/3. Retain every boundary.
                if lo <= target <= hi:
                    kept.append(i)
        keep = kept
    answer = []
    for i in keep:
        left, right = cylinder(d, n, i)
        low, high = sorted((left, right))
        assert low <= target < high, (initial, word, i, left, right, target)
        answer.append((format(i, f'0{n}b'), (right-left, target-left),
                       (high-low, target-low)))
    return answer, trials


def check_rows():
    total = 0
    for label, word, rows in ROWS:
        for initial, expected in rows:
            answer, checks = signed_row(initial, word)
            assert Counter(row[2] for row in answer) == Counter(expected)
            total += checks
            print(label, initial, *answer)
    print('direct endpoint pairs checked:', total)


def direct_image(d, word):
    n = len(word)
    a = int(word, 2)
    left, right = cylinder(d, n, a)
    return right - left, left


def pair(state, first, second):
    d, e, gap = state
    assert len(first) == len(second)
    f, left1 = direct_image(d, first)
    g, left2 = direct_image(e, second)
    return f, g, (gap << len(first)) + left1 - left2


def check_upper_endpoint():
    # Additional finite checks for p.8. These are separate from the
    # five transfer words used for the main theorem.
    assert signed_row(A,'11')[0] == [('10', A, A)]
    assert [cylinder(0,2,i) for i in range(4)] == [(0,2),(2,2),(2,2),(2,0)]
    assert [cylinder(-2,2,i) for i in range(2)] == [(0,0),(0,-2)]
    height = F(1,2)
    for r in range(64):
        assert height == F(2,3) - F(1,6*4**r)
        height = F(1,2) + height/4
    t = F(0)
    for j in range(64):
        assert t == (1-F(1,4**j))/3
        assert tent(2*j, int(t*4**j)) == 2*t*4**j
        t=(1+t)/4
    print('extra prefix, quarter intervals and dyadic endpoints: OK')


def check_identities():
    assert (tent(7, 127),tent(2, 1),tent(2, 2),tent(9, 255),tent(9, 256)) == (7,2,2,263,256)
    assert F(13 * 3 + 2, 3 * 512) < F(6, 49)
    assert sum(F(min(2**i % 7, 7 - 2**i % 7), 7 * 2**i)
               for i in range(3)) * F(8, 7) == F(22, 49)
    assert 10 * F(1, 7) + F(22, 49) == F(92, 49)
    # A counterexample to the unrestricted open-strip successor claim.
    assert F(3, 2)*2 == 2 + 1
    # d=1/2 and x=2/3 would violate the integer-slope bound:
    # (2/3)/sqrt(2) < 1/2 because 2/9 < 1/4.
    assert F(2, 9) < F(1, 4)
    for l in (74, 76, 80, 100, 128, 256, 512):
        D = 64 * (2**l - 1)
        p = format(55*2**(l-2) + 4, f'0{l+7}b')
        q = '0'*((l+56)//2) + '1'*((l-74)//2)
        assert D-2*l-20 > 2*l+30 and D-l-12 >= 3
        assert pair((10,24,2),'001','001') == (11,25,2)
        assert pair((11,25,6),'011','011') == (10,24,6)
        high = (D,D,64)
        assert pair((D-l-2,D-l+12,2), p+'0000000', p+'1111111') == high
        for w in ['01'*(l//2-1),'0'*(l//2-1)+'1'*(l//2-1),'1'*(l//2-1)+'0'*(l//2-1)]:
            assert pair(high,w+'01',w+'10') == high
        assert pair(high,q+'0'+'1'*8,q+'1'+'0'*8) == (D+58,D+72,6)
        for r in (1, 3, D**2):
            N = (sum(len(w) for _,w,_ in ROWS[:3])
                 + 3*(D-l-12) + len(p)+7 + r*l + len(q)+9 + 3*(D+48))
            assert N == 6*D-l+194+r*l
        assert comb(l-2,l//2-1)*(l-1) >= 2**(l-2)
    print('endpoints, connectors, extreme balanced words and lengths: OK')


if __name__ == '__main__':
    if not __debug__:
        raise SystemExit('Remove the -O flag: this verifier requires assertions.')
    check_rows()
    check_identities()
    check_upper_endpoint()
