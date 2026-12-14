"""Fixed numerator 11, odd part 21675. Python 3.10+, assertions enabled.
Run as-is for the four explicit infinite sequences, h<=92, and return counts.
Add --census for the complete exclusion test and the minimality check.
"""
from math import gcd,log2
from collections import defaultdict
from verify_16129 import linear, take, follow, summary, bit
import sys

Q=21675

def direct():
    q=Q
    assert gcd(11,2*q)==1
    W=(2,33326)
    C=(2,33238)
    loops,omega=summary(q,W)
    assert loops==(4,{3400:1})
    assert omega((4,54236))==(6,{2384:1})
    loops,cont=summary(q,C)
    assert loops==(0,{680:13})
    assert cont((2,32662))==(4,{570:1})
    assert cont((3,43781))==(8,{231:1})
    tags={(2,33326):-1,(4,54236):-1,(2,32662):-2,(3,43781):-2}
    small=defaultdict(list)
    for h in range(1,93):
        s,n=follow(q,h,11)
        m=tags[s] if s else 1
        assert m==1 or (m==-1 and h%2==0) or (m==-2 and h%2==1)
        small[m].append(h)
    print('h<=92:', {k:len(v) for k,v in small.items()})
    assert [min(small[j]) for j in [1,-1,-2]]==[1,4,47]
    for a,b,w,inc in [(765,3922,9,4),(2805,8714,33,4),
                       (10455,12416,123,-4),(16065,11818,189,-4)]:
        assert linear(q,a,b,60,format(w,'08b'))==inc
    assert take(q,60,10455*60+12416,112)==(4,54236)
    assert take(q,62,16065*62+11818,118)==(2,32662)
    # (a,b,n0,period,extra digits,required d mod 4,type)
    for a,b,n0,r,k,f,t in [(765,3922,21,24,0,2,1),
                           (46155,52064,34,360,2,0,1),
                           (10455,12416,36,40,0,0,-1),
                           (16065,11818,35,72,0,2,-2)]:
        d,rem=divmod(11*2**n0-b,a)
        h=d-n0+k
        assert rem==0 and pow(2,r,a)==1 and d%4==f
        assert h>=100 and d>r and n0>=k+2
        assert 0<a<q*2**k and a*d+b<q*d*2**k
        if k==2:
            assert (a,b)==(2*q+2805,2*q+8714)
            assert linear_prefix(q,d,2805*d+8714)==(a*d+b)//4
        print('type',t,'n0',n0,'step',r,'h0',h,'d mod 4',d%4)
    print('dimension',log2(13)/680)
    return tags

def linear_prefix(q,d,v):
    a,b=divmod(v+2*q*(d+1),4)
    assert b==0
    e,w,t=bit(q,d,a)
    assert t==1 and bit(q,e,w)==(d,v,0)
    return a

def orbits(q,base):
    tags={}
    for p in range(1,q):
        if p in tags or gcd(p,q)>1:continue
        v=p
        while v not in tags:
            tags[v]=p
            v=v*base%q
    return tags

def census(tags):
    from verify_low_fork_spectrum import read_table,ODDS
    table=defaultdict(dict)
    for row in read_table('例外奇部首分岔标签.csv'):
        q,d,v,m,e=[int(row[k]) for k in ('q','d','v','count','ray_d')]
        if e:table[q][d,v]=m
    assert tuple(sorted(table))==ODDS
    stats={}
    for row in read_table('删除无界首分岔后的逆图.csv'):
        stats[int(row['q'])]=int(row['max_d'])
    assert stats[Q]==92
    both=[]
    for q in ODDS:
        z2=orbits(q,2)
        z4=orbits(q,4)
        by2=defaultdict(set)
        by4=defaultdict(set)
        for (d,v),m in table[q].items():
            by2[z2[v%q]].add(m)
            by4[z4[v*pow(2,-d,q)%q]].add(m)
        pairs=[j for j,S in by2.items() if {-1,-2}<=S]
        if pairs:both.append((q,pairs))
        assert not any({-1,-2}<=S for S in by4.values())
        if q==Q:
            assert {s:m for s,m in table[q].items() if m<0}==tags
            assert by4[z4[11]]=={-1} and by4[z4[11*pow(2,-1,q)%q]]=={-2}
            print('q=21675, mod 4 orbits',sorted((j,sorted(S)) for j,S in by4.items()))
    assert both==[(21675,[11])]
    print('all simultaneous orbits',both)

if __name__=='__main__':
    tags=direct()
    if '--census' in sys.argv:census(tags)
