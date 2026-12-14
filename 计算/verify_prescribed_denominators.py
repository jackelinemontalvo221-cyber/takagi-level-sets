"""Exact checks for 指定奇分母上的可数无穷高度.md, run with assertions on."""
from collections import Counter
from fractions import Fraction
from itertools import product
from math import gcd
from verify_full_dimension import A,B,C,H,J,row
from rank_three_6325 import signed_rank

O = (0,0)
PADS = (H,'011101','01111101','10111101',J)


def scaled(d, w):
    A0 = 0
    for b in map(int,w):
        A0 = 2*A0+(d+1)*b
        d += 1-2*b
        assert d>0
    return d,A0


def example():
    for w in PADS:
        for state in (A,B):
            assert row(state,w) == {state:1}
    assert int(PADS[3],2)-int(PADS[2],2) == 64
    assert row(O,J)=={A:2}
    for w in ('01','001111'):
        assert row(O,w)=={A:2}
        assert row(A,w)=={A:1}
    assert scaled(2,'01')==(2,4)
    assert scaled(2,'010011')==(2,78)
    w = C + PADS[3]*2 + J
    u, q = int(w,2), 2**len(w)-1
    assert (u,q) == (9242618033311,17592186044415)
    assert gcd(u,q)==1 and u%32==31
    for h in range(31):
        if h==0:
            v=J
        elif h%2:
            v='01'*((h+1)//2)
        else:
            v='01'*((h-2)//2)+'001111'
        assert row(O,v)=={A:2}
        y=Fraction(q*int(v,2)+u,q<<len(v))
        assert y.denominator==q<<h
        order,rank,loops=signed_rank(y.numerator,y.denominator,band=200,budget=8000)
        assert rank==2 and Counter(loops)==Counter({(44,0,1):2,(44,1,2):2})
        if h<3:
            print(h,y,order)
            assert order==(192,190,200)[h]
    # Check the valuation and independence from the preceding horizontal block.
    for bits in product('01',repeat=10):
        if bits.count('0')!=5:
            continue
        v='0'*6+''.join(bits)+'1'*6
        for tail,loss in [('01',1),('010011',4)]:
            word='00'+v+tail
            d,k=scaled(0,word)
            assert d==2
            y=Fraction(q*(k+1)+u,q<<len(word))
            assert y.denominator==q<<(len(word)-loss)
    print("Checked 31 exponents, short transfers and both terminal congruences.")


if __name__=='__main__':
    example()
