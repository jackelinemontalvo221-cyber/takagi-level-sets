"""Exact returns, lengths and number of accumulation points, all 33
unbounded first-fork trees of infinite cardinality for 1<q<=131071.
Uses the labels only to check coverage. Returns are recomputed directly.
"""
from verify_low_fork_spectrum import read_table
from functools import lru_cache
from collections import Counter
from verify_16129 import edges
def graph(q,targets,srcs):
    active=set()
    @lru_cache(maxsize=None)
    def reduce(s):
        if s is None:return (1,Counter())
        if s in targets:return (0,Counter({(s,0):1}))
        assert s not in active
        active.add(s)
        ret=step(s)
        active.remove(s)
        return ret
    def step(s):
        t=0
        L=Counter()
        for j,n in edges(q,s):
            f,M=reduce(j)
            t+=f
            for (x,l),m in M.items():
                L[x,n+l]+=m
        return t,L
    return [step(s) for s in targets],[reduce(s) for s in srcs]

# q, base fork, {length:number of returns}, number of singleton exits,
# {source: number of copies of the base (per side)}.
DATA=[
(49,(2,74),{42:2},9,{(2,74):1}),
(225,(3,451),{180:3},4,{(3,451):1}),
(1323,(2,2038),{252:1},8,{(2,2038):1}),
(3969,(3,8003),{378:37},4,{(3,8003):1,(5,11909):1}),
(13005,(5,39017),{408:1},6,{(3,26267):9,(5,39017):1}),
(16129,(2,24450),{1778:1},2,
      {(2,24450):1,(3,32451):25,(4,40452):5,(5,48453):12,(6,56454):72}),
(16129,(4,40330),{3556:5},42,{(2,24836):1,(4,40330):1}),
(16129,(4,40454),{1778:4},13,{(4,40454):1}),
(21675,(2,33238),{680:13},0,{(2,32662):1,(3,43781):1}),
(21675,(2,33326),{3400:1},4,{(2,33326):1,(4,54236):1}),
(37303,(3,74796),{5256:2},9,{(2,57206):1,(3,74796):1}),
(37303,(3,74716),{1314:37},4180,{(5,112019):36}),
(47081,(2,70994),{1012:1,1518:4},106,{(2,70994):1}),
(65025,(3,131083),{14280:1},32,{(3,131083):1}),
(65025,(3,131332),{4080:4,2040:8},57,{(3,131332):1}),
(65025,(4,162952),{10200:8},19,{(4,162952):1}),
(95139,(3,190657),{2790:11},48,{(3,190657):1}),
(114075,(2,172054),{2340:4},39,{(2,172054):1}),
(116281,(2,179258),{3410:1},32,{(2,179258):1}),
(116281,(4,291784),{3410:12},121,{(4,291784):1}),
]

def solve(P):
    # Display only. The theorem uses integer exponents and coefficients.
    lo,hi=0.,1.
    for _ in range(80):
        s=(lo+hi)/2
        if sum(c*2**(-k*s) for k,c in P.items())<1:
            hi=s
        else:
            lo=s
    return round((lo+hi)/2,12)

def verify():
    labels={}
    for row in read_table('例外奇部首分岔标签.csv'):
        q,d,v,m,e=[int(row[k]) for k in ('q','d','v','count','ray_d')]
        if e and m<0:
            labels[q,(d,v)]=m
    assert len(labels)==33
    values=[]
    for q,base,counts,exit_count,sources in DATA:
        (loop,),entries=graph(q,[base],sources)
        assert loop==(exit_count,{(base,k):n for k,n in counts.items()})
        omega=sum(counts.values())==1
        for s,(n,entrances) in zip(sources,entries):
            assert labels.pop((q,s))==(-1 if omega else -2)
            assert sum(entrances.values())==sources[s] and n>=0
        if omega:
            assert exit_count>0
            print(q,'limit points',sorted(set(2*c for c in sources.values())))
        else:
            print(q,'dimension',counts,solve(counts))
            values.append(counts)
    A,B=(2,10994),(4,18134)
    other=(3,14507)
    for s in [A,B,other]:assert labels.pop((7225,s))==-2
    assert not labels
    loops,entries=graph(7225,[A,B],[other])
    assert loops==[(6,{(B,1016):96,(A,4080):33}),
                   (8,{(B,680):32,(A,3744):17})]
    assert entries==[(2,{(A,3913):33,(B,849):96})]
    assert 1016+3744==4080+680==4760
    assert 96*17-33*32==576
    P={680:32,4080:33,4760:576}
    print(7225,'dimension',P,solve(P))
    values.append(P)
    assert len(values)==15
    # Disjoint rational isolating intervals for x=2**(-s).
    den=1000000
    intervals=[]
    for p in values:
        m=max(p)
        def sign(a):
            return sum(c*a**k*den**(m-k) for k,c in p.items())-den**m
        b=int(den*2**(-solve(p)))  # Guess only, then exact integer check
        assert sign(b)<0<sign(b+1)
        intervals.append(b)
    assert len(set(intervals))==15
    print('x in (b,b+1)/10^6. b =',intervals)
    for p in values:
        if p=={5256:2} or p=={42:2}:continue
        # Strict bounds on the root follow by evaluating the sum at
        # 1/5256 and 1/42, using the smallest and largest length.
        assert 2**max(p)<sum(p.values())**5256
        assert 2**min(p)>sum(p.values())**42

if __name__=='__main__':
    verify()
