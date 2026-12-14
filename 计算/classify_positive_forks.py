"""Classify every pure odd root and positive fork using the transition file."""
from math import gcd
from pathlib import Path
from collections import Counter
from struct import Struct
from rational_level_graph import components

ODDS = (49,225,961,1323,3969,5329,7225,13005,16129,21675,37303,47081,
        65025,74529,95139,114075,116281)
HEAD, ROW = Struct('<ii'), Struct('<iiiii')
COUNTABLE = -1
CONTINUUM = -2


def forks(q):
    for d in range(2,q.bit_length()):
        for z in range(1+d%2,1+q//(3<<d),2):
            if gcd(q,z)==1:
                yield d,(q*(d+1)+z)//2


def get_all(path):
    with path.open('rb') as f:
        while data:=f.read(HEAD.size):
            q,n=HEAD.unpack(data)
            table={}
            for _ in range(n):
                d,v,e,w,k=ROW.unpack(f.read(ROW.size))
                assert e>=-1 and k>=0 and (d,v) not in table, (q,d,v,e)
                table[d,v]= (e,w) if e>=2 else None
            assert set(table)==set(forks(q))|{(0,p) for p in range(1,q//2+1) if gcd(q,p)==1}
            yield q,table


def kinds(q,tab):
    # (0,p) for ordinary level and (d,v) for a positive fork.
    # Auxiliary None is one single-path solution, represented as a sink.
    states = [None]+[(0,p) for p in range(1,2*q//3+1) if gcd(q,p)==1]+list(forks(q))
    ids = {state:i for i,state in enumerate(states)}
    edges = [[]]
    for s in states[1:]:
        d,v=s
        if d==0 and 2*v<q:
            dest=[tab[s]]*2
        else:
            if d:
                dest=[tab[s]]
                t=(2*v-q*(d+1))<<(d+1)
            else:
                dest=[]
                t=4*v-2*q
            assert 0<3*t<=2*q
            while 3*t<=2*q:
                dest.extend([(0,t)]*(1 if d else 2))
                t*=4
        edges.append(list(enumerate(ids[x] for x in dest)))
    c,g=components(edges)
    sizes=[0]*len(g)
    for j in reversed(range(len(g))):
        inner=[sum(c[t]==j for _,t in edges[i]) for i in g[j]]
        exits=[c[t] for i in g[j] for _,t in edges[i] if c[t]!=j]
        assert all(k>j for k in exits)
        children=[sizes[k] for k in exits]
        if CONTINUUM in children or max(inner)>=2:
            sizes[j]=CONTINUUM
        elif COUNTABLE in children or max(inner)==1:
            # Every cyclic component here has an exit unless it branches.
            assert exits
            sizes[j]=COUNTABLE
        else:
            assert len(g[j])==1 and (exits or g[j][0]==0)
            sizes[j]=sum(children) if exits else 1
    return {state:sizes[c[i]] for i,state in enumerate(states) if i}

from math import gcd
from fractions import Fraction
def list_candidates(maxq, maxs=2000, maxm=45):
    candidates={}
    for s in range(3,maxs+1,2):
        m=1
        while m<=maxm and pow(2,m,s)!=1: m+=1
        if m>maxm: continue
        z=(2**m-1)//s
        if m%2==0 and pow(2,m//2,s)==s-1: continue
        for a in range(1,s):
            if gcd(a,s)!=1: continue
            t=a*z
            offset=2*t.bit_count()-m
            if offset<=0: continue
            A=sum(min(t%(2**i),2**i-t%(2**i)) for i in range(1,m+1))
            y=Fraction(s*A-a*offset,s*s*z)
            low=2*m+40
            for d in range(low,low+offset):
                F=y+Fraction(a*d,s)
                if F.denominator<=maxq: candidates.setdefault(F.denominator,[]).append((d,F.numerator,format(t,f'0{m}b'),a,s))
    return candidates

def first_fork(d,v,q,limit=100000):
    for t in range(limit):
        assert 0<v<q*d
        z=2*v-q*(d+1)
        if z>0 and d<25 and 3*(z<<d)<=q:
            return d,v,t
        d,v=(d+1,2*v) if z<0 else (d-1,z)
    return None

def compute_transitions(path, report=None):
    candidates=list_candidates(131071)
    assert tuple(sorted(candidates))==ODDS
    tables=list(get_all(path))
    assert tuple(q for q,t in tables)==ODDS
    out=[]
    out.append('q,d,v,count,ray_d,ray_v,word')
    for q,table in tables:
        size=kinds(q,table)
        rays={}
        for d,v,w,a,s in candidates[q]:
            # Direct exact proof of a whole backwards progression.
            shift=2*w.count('1')-len(w)
            assert shift>0 and gcd(q,v)==1 and gcd(a,s)==1 and q*shift*a%s==0
            dv=q*shift*a//s
            u,k=d+shift,v+dv
            assert u-len(w)>q.bit_length()
            for digit in map(int,w):
                z=2*k-q*(u+1)
                assert (z>0)==bool(digit) and 0<k<q*u
                u,k=(u-1,z) if digit else (u+1,2*k)
            assert (u,k)==(d,v)
            # Equality of affine coefficients at the next translated start
            # follows from [w]/(2**len(w)-1)=a/s.
            assert int(w,2)*s == a*((1<<len(w))-1)
            j,r,steps=first_fork(d,v,q)
            rays.setdefault((j,r),(d,v,w))
        values=Counter()
        for j,r in forks(q):
            v=size[j,r]
            if (j,r) in rays:
                d,t,w=rays[j,r]
                values[v]+=1
            else:
                d,t,w=0,0,'-'
            out.append(f'{q},{j},{r},{v},{d},{t},{w}')
        print(q,len(rays),sorted(values), "all C/omega",
              sum(int(x==CONTINUUM) for x in size.values()),
              sum(int(x==COUNTABLE) for x in size.values()))
    content=chr(10).join(out)+chr(10)
    if report is not None:
        if report.exists():assert report.read_text(encoding="utf8")==content
        else:
            with report.open("x",encoding="utf8",newline=chr(10)) as stream: stream.write(content)
    return content


if __name__=='__main__':
    base=Path(__file__).resolve().parent
    compute_transitions(base/'例外奇部正向分岔表.bin',base/'例外奇部首分岔标签.csv')
