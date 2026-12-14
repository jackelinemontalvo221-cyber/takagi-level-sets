"""Standalone integer proof of the 1323 and 16129 families. No input files.

Run normal (not optimized) Python 3.10+. None is a proven rational singleton.
(0,v) describes T=v/q. (d,v), d>0, describes F_d=v/q at a fork.
All edge lengths count actual binary places, including reflected pieces.
"""
from math import gcd,log2
from collections import Counter
from functools import lru_cache

def fork(q,d,v):
    z=2*v-q*(d+1)
    return d>=2 and d<20 and 0<3*z*(1<<d)<=q

def bit(q,d,v):
    assert 0<v<q*d and not fork(q,d,v)
    z=2*v-q*(d+1)
    assert z!=0
    return (d+1,2*v,0) if z<0 else (d-1,z,1)

def linear(q,A,B,H,w):
    """One computation works for all initial slopes d>=H.
    At any intermediate state (d+t,v+t*a), 0<a<q. The sign of
    2*a-q agrees with the bit, so |z| increases with t.
    """
    d,v,a=H,A*H+B,A
    for b in map(int,w):
        assert 0<a<q and (2*a-q)*(2*b-1)>0
        d,v,j=bit(q,d,v)
        assert b==j
        a=2*a-q*b
    assert 0<v<q*d and a==A and v==A*d+B and d!=H
    return d-H

def take(q,d,v,n):
    for _ in range(n):
        d,v,j=bit(q,d,v)
    assert fork(q,d,v)
    return (d,v)

def follow(q,d,v):
    seen=set()
    for n in range(50000):
        if fork(q,d,v):return ((d,v),n)
        if (d,v) in seen:return (None,n)
        seen.add((d,v))
        if d>=48:
            # Direct rational check for an outward periodic tail.
            e=d
            c=w=0
            u=v
            for k in range(1,15):
                e0=e
                e,u,b=bit(q,e,u)
                c=2*c+b*(e0+1)
                w=2*w+b
                M=(1<<k)-1
                if e>d and 0<w<M and v*M*M==q*(c*M+(e-d)*w):
                    return (None,n)
        d,v,_=bit(q,d,v)
    raise AssertionError('inconclusive')

def edges(q,s):
    d,v=s
    if d==0 and 2*v<q:
        j,t=follow(q,2,4*v)
        return [(j,t+2)]*2
    out=[]
    if d:
        assert fork(q,d,v)
        z=2*v-q*(d+1)
        j,t=follow(q,d-1,z)
        out.append((j,t+1))
        u=z<<(d+1)
    else:
        u=4*v-2*q
    k=d+2
    assert 0<3*u<=2*q
    while 3*u<=2*q:
        out.extend([((0,u),k)]*(1 if d else 2))
        u*=4
        k+=2
    return out

def summary(q,s):
    """Stop at first return to s. All other reachable states must be acyclic."""
    active=set()
    @lru_cache(maxsize=None)
    def reduce(x):
        if x is None: return (1,Counter())
        if x==s:return (0,Counter({0:1}))
        assert x not in active
        active.add(x)
        a=join(x)
        active.remove(x)
        return a
    def join(x):
        terminals=0
        loops=Counter()
        for y,n in edges(q,x):
            t,z=reduce(y)
            terminals+=t
            for m,c in z.items():
                loops[n+m]+=c
        return terminals,loops
    return join(s),reduce

def count_points(q,root):
    """Finite part and number of copies of the countable one-loop set."""
    target=(2,24450)
    _,red=summary(q,target)
    t,z=red(root)
    return 2*t,2*sum(z.values())

def main():
    q=1323
    assert gcd(315*1+704,2*q)==1 and 315%21==0
    assert linear(q,315,704,3,'001111')==-2
    assert take(q,1,1019,1)==(2,2038)
    loop,red=summary(q,(2,2038))
    assert loop==(8,{252:1})
    print('1323, p=315h+704, h odd >=1:',loop,'per side')
    q=16129
    assert q==127**2
    for a,b in [(127,894),(8001,8448),(5969,10400),(3937,8416)]:
        assert a%127==0 and b%127 and (a+b)%2==1
    assert linear(q,127,894,1,'0000001')==5
    assert linear(q,8001,8448,7,'0111111')==-5
    assert linear(q,5969,10400,5,'0101111')==-3
    assert linear(q,3937,8416,4,'0011111')==-3
    loop,red=summary(q,(2,24450))
    assert loop==(2,{1778:1})
    print('16129, p=8001h+8448:',loop,'at the loop state')
    for r,want in zip(range(2,7),[2,50,10,24,144]):
        s=take(q,r,8001*r+8448,0)
        extra,copies=count_points(q,s)
        assert copies==want
        print(' h mod 5',r%5,'state',s,'extra',extra,'copies',copies)
    for a,b,r,n,t,m,k in [(5969,10400,2,2,10,5,3556),
                           (5969,10400,4,2,42,5,3556),
                           (3937,8416,3,1,13,4,1778)]:
        s=take(q,r,a*r+b,n)
        loop,red=summary(q,s)
        assert loop==(t,{k:m}),loop
        print(' h mod 3',r%3,'state',s,loop,'dimension',log2(m)/k)
    for a,b,r,n,want in [(5969,10400,3,2,18),(3937,8416,1,1,66),(3937,8416,2,1,18)]:
        s=take(q,r,a*r+b,n)
        t,copies=count_points(q,s)
        assert (t,copies)==(want,0)
        print(' finite',a,b,'h mod 3',r%3,want)
    for h in [3,5,7,11]:
        print(h, q<<h, 127*h+894,8001*h+8448,
              5969*h+10400 if h%3 else 3937*h+8416)

if __name__=='__main__':
    main()
