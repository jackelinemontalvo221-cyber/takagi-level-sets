"""Verify existence for all h=1,...,99 by small, explicit witnesses."""
from math import gcd
from pathlib import Path
import csv
from classify_positive_forks import first_fork, ODDS
from verify_low_fork_spectrum import read_table,BASE

def unique(q,d,v):
    """A direct cycle or an outward rational ray at a doubling checkpoint."""
    steps=0
    for i in range(17):
        a,b=d,v
        if d>=48:
            e,w=d,v
            u=0
            for k in range(1,29):
                z=2*w-q*(e+1)
                u=2*u+int(z>0)
                e,w=(e+1,2*w) if z<0 else (e-1,z)
                if e>d and 0<u<2**k-1 and (w-v)*(2**k-1)==q*(e-d)*u:
                    return True
        for _ in range(1<<i):
            z=2*v-q*(d+1)
            if z>0 and d<20 and (3<<d)*z<=q:
                return False
            d,v=(d+1,2*v) if z<0 else (d-1,z)
            if (d,v)==(a,b):
                return True
            steps+=1
    return False

def cover(q,roots,H=99):
    """Find positive certificates only. A miss would stop the script."""
    hit={}
    seen=set()
    stack=[(*s,0) for s in roots]
    while stack and len(hit)<H:
        d,v,t=stack.pop()
        if (d,v) in seen or d>H+30 or t>3000: continue
        seen.add((d,v))
        if v%2 and d<=H: hit.setdefault(d,v)
        for j,r in [(d-1,v),(d+1,v+(d+2)*q)]:
            if j==0 or r%2:continue
            z=r-(j+1)*q
            if z>0 and j<20 and 3*(z<<j)<=q:continue
            stack.append((j,r//2,t+1))
    assert len(hit)==H
    return hit

def main():
    labels={q:{} for q in ODDS}
    needed={q:{1} for q in ODDS}
    for r in read_table('例外奇部首分岔标签.csv'):
        q,d,v,k,e=map(int,(r[j] for j in ['q','d','v','count','ray_d']))
        labels[q][d,v]=k
        if e and k<0:needed[q].add(k)
    name='小指数窗口的全套见证.csv'
    path=BASE/name
    if not path.exists():
        out=['q,count,h,p']
        for q in ODDS:
            for m in sorted(needed[q]):
                if m<0:
                    hit=cover(q,[s for s,k in labels[q].items() if k==m])
                else:
                    hit={h:next(p for p in range(1,h*q,2) if gcd(q,p)==1 and unique(q,h,p)) for h in range(1,100)}
                for h,p in sorted(hit.items()):
                    out.append(f'{q},{m},{h},{p}')
            print('built',q,flush=True)
        with path.open('x',encoding='utf8',newline='') as f:
            f.write('\n'.join(out)+'\n')
    todo={(q,m,h) for q in ODDS for m in needed[q] for h in range(1,100)}
    print('checking',len(todo))
    for row in read_table(name):
        q,m,h,p=map(int,(row[k] for k in ['q','count','h','p']))
        todo.remove((q,m,h))
        assert 0<p<q*h and gcd(2*q,p)==1
        if m==1:
            assert unique(q,h,p)
        else:
            d,v,t=first_fork(h,p,q,3001)
            assert labels[q][d,v]==m
    assert not todo
    print('all certificates valid')

if __name__=='__main__':
    main()
