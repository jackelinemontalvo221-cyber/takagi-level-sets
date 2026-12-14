"""Audit the first-fork census and the exact spectrum recurring near height 0.

Use ordinary Python, without -O. The three large inverse-tree enumerations are
read here, not rerun. See positive_fork_forest.ps1 for the full enumerator.
"""
from pathlib import Path
from math import gcd, lcm
from collections import defaultdict
import csv
from classify_positive_forks import get_all, list_candidates, first_fork, kinds, forks, ODDS

BASE=Path(__file__).resolve().parent
cand=list_candidates(131071)


def sources(q,table):
    """Group all verified descending lines and their complements by size."""
    sizes=kinds(q,table)
    hit=defaultdict(set)
    for d,v,w,a,s in cand[q]:
        dd,vv,t=first_fork(d,v,q)
        delta=w.count('1')*2-len(w)
        c=s*v-(q*a)*d
        hit[sizes[dd,vv]].add((q*a,c,delta,d%delta,s))
        hit[1].add((q*(s-a),c,delta,(-d)%delta,s))
        assert d<=90 and len(w)<=45 and s<=2000 and q*a*delta%s==0
        assert int(w,2)*s == a*((1<<len(w))-1)
    return hit


def prefix(q,U,h):
    d,v=h,0
    for b in U:
        v=2*v+int(b)*q*(d+1)
        d+=1-2*int(b)
    return d,v


def reach(q,L,k):
    """Cover h>=100 by congruence classes after adding at most k digits."""
    mod=lcm(*(u for a,c,u,f,s in L))*(1<<(k+1))
    hit=[False]*mod;check=[]
    for n in range(k+1):
        for b in range(1<<n):
            U=f'{b:0{n}b}' if n else ''
            d,v=prefix(q,U,0)
            for a,c,u,f,s in sorted(L):
                st=(f-d)%u
                numerator=(s*q*b+a)*st+s*v+a*d+c
                assert numerator%s==0
                z=numerator//s
                M=2<<(n)
                dd=u*(s*q*b+a)//s
                assert u*(s*q*b+a)%s==0
                g=gcd(M,dd)
                if (M//2-z)%g:continue
                length=u*(M//g)
                h0=st+u*(((M//2-z)//g*pow(dd//g,-1,M//g))%(M//g))
                assert mod%length==0
                if not all(hit[h0::length]):
                    # First accepted h>=100. Check the affine formula and forced prefix.
                    h=100+(h0-100)%length
                    t,w=prefix(q,U,h)
                    assert t%u==f and (a*t+c)%s==0
                    r=(a*t+c)//s
                    p=(w+r)>>n
                    assert 0<r<t*q and 0<p<h*q and gcd(p,2*q)==1 and p<<n==w+r
                    # Slope of p(h) in (0,q) preserves both strict inequalities.
                    assert 0<s*q*b+a<s*q*(1<<n)
                    assert (s*q*b+a)*length%(s*M)==0
                    check.append((h0,length,U,a,c,u,f,s))
                    hit[h0::length]=[True]*(mod//length)
        if all(hit):return n,check
    return (hit.count(False),mod),check

def read_table(name):
    with (BASE/name).open(encoding='utf8',newline='') as f:
        yield from csv.DictReader(f)

def inspect():
    rows=[]
    for name in ['正内点分岔逆图_8191.csv','正内点分岔逆图_8193至65535.csv','正内点分岔逆图_65537至131071.csv']:
        rows.extend(read_table(name))
    assert sorted(int(r['q']) for r in rows)==list(range(3,131072,2))
    assert all(r['status'] in ('closed','open') for r in rows)
    assert sorted(int(r['q']) for r in rows if r['status']=='open')==list(ODDS)
    closed=[r for r in rows if r['status']=='closed']
    assert len(closed)==65518 and sum(int(r['visited']) for r in closed)==360344024585
    assert max((int(r['max_d']),int(r['q'])) for r in closed)==(2796,86069)
    print('closed forests',len(closed),'max d = 2796 at q=86069')
    cut=list(read_table('删除无界首分岔后的逆图.csv'))
    assert tuple(int(r['q']) for r in cut)==ODDS and all(r['status']=='closed' for r in cut)
    assert sum(int(r['visited']) for r in cut)==40657771
    assert max((int(r['max_d']),int(r['q'])) for r in cut)==(394,16129)
    tagged=defaultdict(dict)
    through=defaultdict(set)
    for r in read_table('例外奇部首分岔标签.csv'):
        q,d,v,k,e,w=map(int,(r[j] for j in ['q','d','v','count','ray_d','ray_v']))
        assert (d,v) not in tagged[q]
        tagged[q][d,v]=k
        if e:
            assert first_fork(e,w,q)[:2]==(d,v)
            through[q].add((d,v))
    assert tuple(sorted(cand))==tuple(sorted(tagged))==ODDS
    tests=list(get_all(BASE/'例外奇部正向分岔表.bin'))
    assert tuple(q for q,_ in tests)==ODDS
    recurrent=defaultdict(list)
    print('q   roots  unbounded   ordinary sizes occurring infinitely often (-1 = countable, -2 = continuum)')
    for (q,table),r in zip(tests,cut):
        sizes=kinds(q,table)
        assert tagged[q]=={s:sizes[s] for s in forks(q)}
        assert len(tagged[q])-len(through[q])==int(r['roots_scanned'])
        assert {first_fork(d,v,q)[:2] for d,v,w,a,s in cand[q]}==through[q]
        hit=sources(q,table)
        assert {sizes[s] for s in through[q]}==set(hit)-{1}
        for m,L in sorted(hit.items()):
            if m in (1,-1,-2):
                n,proof=reach(q,L,4)
                assert isinstance(n,int) and n<=4 and proof
            recurrent[m].append(q)
        print(q,len(tagged[q]),len(through[q]),sorted(2*m if m>0 else m for m in hit))
    assert recurrent[-1]==[1323,13005,16129,21675,65025,116281]
    assert recurrent[-2]==[49,225,3969,7225,16129,21675,37303,47081,65025,95139,114075,116281]
    assert set(recurrent[-2])&set(recurrent[-1])=={16129,21675,65025,116281}
    print('total roots',sum(map(len,tagged.values())), 'unbounded',sum(map(len,through.values())))

if __name__=='__main__':
    inspect()
