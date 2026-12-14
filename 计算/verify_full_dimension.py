"""Finite identities for 恰可数无穷水平集的高度集合具有满维数.md.

No search, floating point or third-party package. The proof for every
even L >= 74 is in the accompanying note. Tests never build 2**L letters.
"""
from collections import Counter
from math import comb

A = (2, 1)
B = (6, 5)
C = '100001100111111101'
U = '101000101000001000100000011101'
R = '000111111111111111110101'
H = '0101'
J = '0010011111'
S = '1111'


def advance(states, word, interior=False):
    """All branches including the upper boundary until the very last step."""
    for bit in map(int, word):
        new = Counter()
        for (d, k), multiplicity in states.items():
            z = 2*k + bit
            options = ((d+1, z), (d-1, z-d-1)) if d else ((1, z), (1, z))
            for e, j in options:
                if 0 <= j <= e:
                    new[e, j] += multiplicity
        states = new
    if interior:
        # Discard when followed by a fractional part greater than 1/2.
        assert (0, 0) not in states
        states = Counter({(e,j):v for (e,j),v in states.items() if j < e})
    return states


def row(s, word, interior=False):
    return advance(Counter({s: 1}), word, interior)


def finite_checks():
    for word, start, end, cut in [
        (C,A,{A:1,B:2},True), (C,B,{B:1},True),
        (C[1:],(1,0),{A:1},True), (C[1:],(3,3),{B:2},True),
        (U,A,{(10,1):1},False), (U,B,{(24,3):1},False),
        (R,(10,5),{A:1},False), (R,(24,11),{B:1},False),
        (H,A,{A:1},False), (H,B,{B:1},False),
        (J,A,{A:1},False), (J,B,{B:1},False),
        (S,A,{A:1},False), (S,B,{A:1},False),
        ('10011101',A,{B:1},False), ('10011101',B,{A:1},False),
        ('01',(0,0),{A:2},False), ('001111',(0,0),{A:2},False),
        ('01',A,{A:1},False), ('001111',A,{A:1},False),
        *((w,s,{s:1},False) for w in ('011101','01111101','10111101') for s in (A,B)),
    ]:
        found = row(start, word, cut)
        print(word, start, dict(found))
        assert found == end, (word, found, end)


def horizontal(s, first, second):
    d, e, delta = s
    assert len(first) == len(second)
    for b, c in zip(map(int,first), map(int,second)):
        delta = 2*delta - c*(e+1) + b*(d+1)
        d += 1-2*b
        e += 1-2*c
        assert d >= 10 and e >= 10 and -d < delta < e
    return d,e,delta


def long_check(L):
    assert L >= 74 and L % 2 == 0
    D = 64*((1<<L)-1)
    assert horizontal((10,24,2),'001','001') == (11,25,2)
    assert horizontal((11,25,6),'011','011') == (10,24,6)
    P = f'{55*(1<<(L-2))+4:0{L+7}b}'
    assert len(P) == L+7 and P.count('1') == 6
    start = (D-L-2,D-L+12,2)
    high = (D,D,64)
    assert horizontal(start, P+'0'*7, P+'1'*7) == high
    # The common balanced part leaves equal slopes, multiplying delta by 2**(L-2).
    for w in ('01'*(L//2-1), '0'*(L//2-1)+'1'*(L//2-1),
              '1'*(L//2-1)+'0'*(L//2-1)):
        assert horizontal(high,w+'01',w+'10') == high
    Q = '0'*((L+56)//2)+'1'*((L-74)//2)
    assert len(Q)==L-9 and Q.count('0')-Q.count('1')==65
    assert horizontal(high, Q+'0'+'1'*8, Q+'1'+'0'*8) == (D+58,D+72,6)
    overhead = len(C)+len(U)+3*(D-L-12)+(L+14)+L+3*(D+48)+len(R)
    assert overhead == 6*D-L+194
    return overhead


if __name__ == '__main__':
    finite_checks()
    for L in (74, 76, 80, 100, 256, 1000, 2048, 16384):
        print('Length', L, 'overhead bit length', long_check(L).bit_length())
    assert comb(16382,8191)**1000 > 1 << (16384*999)
    print('All finite assertions passed.')
