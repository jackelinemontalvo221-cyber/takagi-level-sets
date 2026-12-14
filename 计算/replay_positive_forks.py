"""Replay every recorded first-fork step in Python with unbounded integers.

No probabilistic truncation, no reliance on the C# cycle/ray detection.
A row ending with -1 must pass the prefix-identity test for a rational
outward ray. A row ending with 0 must be an actual repeated state.
"""
from pathlib import Path
from time import perf_counter
from classify_positive_forks import HEAD, ROW, ODDS

def ray(q,d,v):
    # The prefix constant c includes the initial linear term d*[w].
    # For t=0.www..., F_d(t)=(c+delta*t)/(2**m-1).
    assert d>=48
    c,u,e=0,0,d
    for m in range(1,29):
        b=int(2*((v<< (m-1))-q*c)>q*(e+1))
        c=2*c+(e+1)*b
        u=2*u+b
        e+=1-2*b
        M=(1<<m)-1
        if e>d and 0<u<M and v*M*M==q*(c*M+(e-d)*u):
            return True
    return False

def replay(q,row):
    d,v,e,w,n=row
    if d==0:
        d,v=2,4*v
    else:
        v=2*v-q*(d+1)
        d-=1
    assert 0<v<q*d
    # Last power-of-two checkpoint strictly before the claimed repeat.
    # If a period ends on the next checkpoint, we retain the previous one.
    if e==0:
        assert n>0
        k=(1<<(n.bit_length()-1))-1
    else:
        k=0
    for a in (k,n-k):
        d0,v0=d,v
        for _ in range(a):
            v+=v
            if v<q*(d+1):
                d+=1
            else:
                v-=q*(d+1)
                if d<17:
                    assert v>0 and (3*v<<d)>q
                d-=1
    assert 0<v<q*d
    if e==0:
        assert (d0,v0)==(d,v)
    elif e==-1:
        assert ray(q,d,v)
    else:
        assert (e,w)==(d,v) and 0<3*((2*v-(d+1)*q)<<d)<=q

def main():
    base=Path(__file__).resolve().parent
    qs=[]
    total=count=0
    t=perf_counter()
    with (base/'例外奇部正向分岔表.bin').open('rb') as f:
        while buf:=f.read(HEAD.size):
            q,num=HEAD.unpack(buf)
            qs.append(q)
            for _ in range(num):
                row=ROW.unpack(f.read(ROW.size))
                replay(q,row)
                count+=1
                total+=row[-1]
            print(q,count,total,round(perf_counter()-t,1),flush=True)
    assert tuple(qs)==ODDS and count==239474 and total==2493215355

if __name__=='__main__':
    main()
