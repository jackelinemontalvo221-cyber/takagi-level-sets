"""Finite certificates for the omega^2 construction, Python >= 3.10.

Run with python -B verify_omega_squared.py. No local imports or packages.
This verifies the short transfer tables by two methods and checks families
at sample indices. It does not unroll the astronomical or infinite words.
"""
from collections import Counter
from fractions import Fraction
from itertools import product
from math import gcd, lcm

if not __debug__:
    raise RuntimeError("Run without -O")

A, S = (2, 1), (8, 6)
Y = [(10, 2), (12, 8), (12, 6), (12, 10)]
START = '01000110000111010100001010111000010111010011110001110010111011100100000000001000101001110101110000101010011000000001010101111000'
ROOT = '1'+'00100'+'100011000'+START

def D(m):
    return (4**m,(4**m+2)//3)

def C(m,j):
    d = 4**m
    j %= 2*m
    return (d,(d+1-2*4**j)//3) if j<m else (d+2,(2*d+5+2*4**(j-m))//3)

def bits(w):
    return ''.join(format(int(c),'02b') for c in w)

def tent(n,x):
    return sum(min(x%(1<<i), -x%(1<<i)) for i in range(1,n+1))

def both(s,w):
    """Count all signed prefixes. Retain upper endpoint candidates."""
    d,k=s
    layer={0:(d,k,())}
    y=k
    for n,z in enumerate(map(int,bits(w)),1):
        y=2*y+z
        new={}
        for x,(e,j,r) in layer.items():
            for a in (0,1):
                t=2*x+a
                # Direct integer endpoints, independent of slope update.
                L,R=d*t+tent(n,t),d*(t+1)+tent(n,t+1)
                f,h=e+1-2*a,2*j+z-(e+1)*a
                assert (R-L,y-L)==(f,h)
                assert (min(L,R)<=y<=max(L,R))==(min(0,f)<=h<=max(0,f))
                if min(L,R)<=y<=max(L,R):
                    new[t]=(f,h,r+((n,) if R==L else ()))
        layer=new
        assert layer
    return Counter(((abs(e),j-min(0,e)),r) for e,j,r in layer.values())

def one(s,w,t):
    assert both(s,w)==Counter({(t,()):1}), (s,w,t,both(s,w))

def main(s,w):
    d,k=s
    assert 0<=k<d
    for z in map(int,bits(w)):
        j=2*k+z
        a=int(j>d)
        k=j-a*(d+1)
        d+=1-2*a
        assert 0<=k<d
    return d,k

def small():
    for i in range(4):
        one(Y[i],'0',Y[(i+1)%4])
        one(Y[i],'1'*9,(10,7))
    for w in ['100','1100','1111100']:
        one(Y[0],w,Y[0])
    for s,w,t in [
        (A,'1',A), (A,'0110001',(10,1)),
        ((10,1),'0'*26,(16,14)), ((16,14),'0'*5,(16,14)),
        ((16,14),'1'*5,(10,7)), ((10,7),'1',(10,7)),
        ((10,7),'0000',Y[2]), (Y[2],'0000',Y[2]),
        (Y[2],'1001110'+'1'*9,(10,7)), ((10,7),'000',Y[1]),
        (Y[1],'0000',Y[1]), (A,'00100',S), (S,'100011000',Y[0]),
        (Y[2],'11',(10,7)), (Y[0],'111',(10,7)), ((10,7),'00',Y[0]),
        ((10,7),'03',(10,5)), ((10,5),'111',(8,3)), ((8,3),'1',(8,3)),
        ((8,3),'2',(8,4)), ((8,4),'0',S), (S,'0',S)]:
        one(s,w,t)
    assert len(START)==128
    assert both(Y[0],START)==Counter({((136,0),()):1,((138,138),()):1})
    assert both((0,0),ROOT)==Counter({((136,0),()):2,((138,138),()):2})
    print("Short transfer tables and initial word: OK")
    print("Common prefix in base 4:",ROOT)

def phase_test():
    for m in range(3,18):
        one(D(m),'3'+'1'*(m-1),C(m,m-1))
        one(C(m,0),'1'*(2*m),C(m,0))
        one(C(m,-1),'2',D(m))
        one(C(m,m),'0'*m+'1',(4**m+2,1))
        for t in range(2,m):
            one(C(m,-t-1),'2'+'1'*(m+t),C(m,m))
        for off in [0,4,(4**m-4)//3]:
            d,k=D(m)
            one((d,k+off),'3'+'1'*(m-1),C(m,m-1))
    for m in range(3,7):
        d,k=D(m)
        for x in product("01",repeat=m-1):
            off=int("".join(x)+"0",4)
            one((d,k+off),'3'+'1'*(m-1),C(m,m-1))
    print("Activation phase, including late carry and stored offsets: OK")

def symbolic_activation():
    # The large central run of binary zeros is advanced in closed form.
    # Test all small parameters for the closed-form transition.
    for m in range(3,13):
        d=4**m
        out=both(C(m,m),'0'*m)
        assert out==Counter({((d,0),()):1,((d+2,d+2),()):1})
        for e in [2,3,4,7,17]:
            for z in [0,1]:
                for a in [0,1]:
                    j=2*e+z-(e+1)*a; f=e+1-2*a
                    assert (0<=j<=f)==(z==0 and a==1)
        assert both((2,2),'01')==Counter({(A,(2,)):2})
        assert main((d,0),'0001')==(d+8,1)
    for m in range(3,11):
        for i in range(3,15):
            if i%m==0:continue
            t=2*gcd(m,i)
            N=next(n for n in range(2*max(i,m),2*max(i,m)+2*i*m+1)
                   if (n+1)%(2*i)==0 and (n+1+t)%(2*m)==0)
            v='3'+'1'*N+'2'
            one(D(i),v,D(i))
            w=v+('1'*(m+t)+'0'*m if t<m else '0'*(m-1))
            d=4**m
            assert both(D(m),w)==Counter({((d,0),()):1,((d+2,d+2),()):1})
    print("CRT selectivity and candidate states: OK")

def digit_algebra():
    p=int('1001110',4)
    assert 3*p+1==12541
    # Test the sparse identity for small exponents a and b by inserting
    # the corresponding constant term; no large 4^m needs to be formed.
    for a in range(1,6):
        P=4**a
        for m in range(1,61):
            d=4**m; X=2*(d-P)//3+1; M=P-m
            lhs=(2*d+4+2*m)*X+2*(d-P)//3+2*a-d*d
            rhs=(d*d-4*P*P-4*(M-4)*d+4*(M-1)*P)//3+4-2*M+2*a
            assert lhs==rhs
            if m>a: assert tent(4*m,X)==2*m*X+2*(d-P)//3+2*a
    for s in [27,47,67,107]:
        M=12541*4**s; a=M-2
        assert M%4==0 and (a-s-7)%4==0 and (a+1)%4==3 and (s-1-26)%5==0
        assert (M-4)//3==p*4**s+(4**s-4)//3
        assert (M-1)//3==p*4**s+(4**s-1)//3
    print("Sparse formula, endpoint polynomial and congruences: OK")

def ramp():
    for dual in [False,True]:
        h=136 if not dual else 2*4**36+2*36+2*6+2  # same entry residues
        low=1
        for n in range(36 if dual else 4, 52):
            E=4**n
            for b in range(4):
                if dual and n==36 and b<3:continue
                r=(1,1,3,5)[b]
                L=n+(1,1,2,3)[b]; l=(1,1,1,2)[b]
                if dual:
                    i=(n+(-1,-2,0,1)[b])%4
                    j=(n+(0,-1,2,1)[b])%4
                    v=('0'*(6-i)+'11'+'0'*(3+i) if r==1 else
                       '0'*(4-i)+'111'+'0'*(4+i) if r==3 else
                       '0'*(8-i)+'1'+'0'*(2+i))
                    begin=('1','11','11111','1')[b].ljust(L-11,'0')
                    one(Y[0],begin,Y[i]);one(Y[i],v,Y[j])
                    q=int(begin+v,4)
                    assert q%8==0
                else:
                    q=(E,5*E//4,341*E//64,4**(n+2)+4**(n-3))[b]
                assert 4**(L-1)<=q<4**L and not q%4
                assert all((q>>(2*k)&3)<2 for k in range(L))
                d=q//5-2 if r==5 else (q-2)//r
                assert q==(5*(d+2) if r==5 else r*d+2)
                assert d%2==0
                z=(d-h)//2-(L-l)
                assert z>=0 and 2*z+1<h+2 and q//4**l<d-2*L
                if dual:
                    assert (low+z)%4==0
                    low=j
                h=d-2*(r==3)
                x={1:1,3:3,5:5}[r]
                assert q==tent(2*L,x)+(d-2*(L-l))*x
            assert Fraction(79,100)<Fraction(h,4**(n+1))<Fraction(82,100)
    for N in range(5,22):
        d=4**N
        R=lcm(N,6,10)-1 if N%2==0 else N-1
        w='1'*(2*N-1)+'03'+'1'*R+'2'
        one((d-2*N,0),w,D(N))
        for s in Y:one(s,w+'0',S)
        if N%2==0:
            for i in [3,5]:one(D(i),w,D(i))
    print("Single and simultaneous ramps, 16 phase cases and loading: OK")

if __name__=='__main__':
    small()
    phase_test()
    symbolic_activation()
    digit_algebra()
    ramp()

