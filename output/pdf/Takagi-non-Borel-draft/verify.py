"""Read the appendix of main.tex and verify all its finite transitions.

Python 3.10 or later, standard library. Run python -B verify.py.
The extra tests sample parameter families. They are not a proof of the
universal lemmas, the infinite construction, or the descriptive conclusions.
"""
from collections import Counter
from math import gcd, lcm
from pathlib import Path
import re

if not __debug__:
    raise SystemExit("Run without -O or -OO to enable checks.")

doc = Path(__file__).with_name('main.tex').read_bytes()
tex = doc.decode('utf8')
row = re.compile(r'^(?:\((\d+),(\d+)\)|(\d+)) & '
                 r'\$\\w\{([0-3]+)\}\$ & \$\\w\{([0-3]+)\}\$ & '
                 r'\((\d+),(\d+)\) ',re.M)
rows = row.findall(tex.split(r"\appendix",1)[1])
assert len(rows)==40, len(rows)
START = ''.join(w for _,_,i,w,*_ in rows if i)
ROOT = '1'+'00100'+'100011000'+START

def bits(w):
    return ''.join(format(int(x),'02b') for x in w)

def signed(s,w):
    """Explore both bits. Keep the address and the entire return list."""
    paths=[(*s,'',())]
    for n,z in enumerate(bits(w),1):
        layer=[]
        for e,h,p,r in paths:
            for b in (0,1):
                f=e+1-2*b
                j=2*h+int(z)-(e+1)*b
                if min(0,f)<=j<=max(0,f):
                    layer.append((f,j,p+str(b),r+((n,) if f==0 else ())))
        paths=layer
    return paths

def check_intermediate(start,w,t,is_last):
    """Confirm all temporary branches mentioned just before Table 2."""
    expected={
        (A,'0110001'):[(2,4),(8,14)],
        (A,'00100'):[(2,6)],
        (S,'100011000'):[(6,10)]
    }.get((start,w),[])
    if is_last:
        expected=[(32,None)]
    e,k=start
    extra=[]
    observed=[]
    for n,(z,b) in enumerate(zip(bits(w),bits(t)),1):
        z,b=int(z),int(b)
        # Advance every previous alternative separately, retaining multiplicity.
        layer=[]
        for h,x in extra:
            for bit in (0,1):
                f=h+1-2*bit
                j=2*x+z-(h+1)*bit
                if min(0,f)<=j<=max(0,f):
                    layer.append((f,j))
        if extra and not layer:
            observed[-1]=(observed[-1][0],n)
        if 2*k+z==e+1:
            assert b==1 and not layer
            observed.append((n,None))
            layer.append((e+1,e+1))
        extra=layer
        e,k=e+1-2*b,2*k+z-(e+1)*b
        assert e>0 and 0<=k<e
        assert len(extra)<=1
    assert observed==expected,(start,w,observed)
    assert extra==([(138,138)] if is_last else [])

def appendix():
    s=Y[0]
    seed_index=0
    for a,b,i,w,t,x,y in rows:
        if i:
            seed_index+=1
            assert int(i)==seed_index
            start=s
            s=(int(x),int(y))
        else:
            start=(int(a),int(b))
        target=(int(x),int(y))
        assert len(t)==len(w)
        check_intermediate(start,w,t,i=='8')
        expected=[(*target,bits(t),())]
        if i=='8':
            expected.append((138,138,bits(t)[:-1]+'0',()))
        assert Counter(signed(start,w))==Counter(expected), (start,w,t)
        # Independent range calculation, without the address column.
        assert count(start,w)==Counter(((d,k),r) for d,k,_,r in expected)
        # Check the displayed address directly by the endpoint formula.
        n=2*len(w)
        X=int(t,4)
        S_n=sum(min(X%(1<<j),(-X)%(1<<j)) for j in range(1,n+1))
        d,k=start
        assert (d+n-2*X.bit_count(),(k<<n)+int(w,4)-d*X-S_n)==target
    assert seed_index==8 and s==(136,0)
    print('Appendix: 32 short rows and 8 seed rows verified by three calculations')
    print('All intermediate branch positions and disappearance times verified')

A = (2, 1)
Y = [(10,2), (12,8), (12,6), (12,10)]
S = (8,6)
def D(m):
    return (4**m, (4**m+2)//3)

def K(m):
    return D(m)[1]

def count(start, word):
    """Exact overlap with the entire OPEN vertical word interval.

    At level n the left height on cell i, in units of 2^-n, is
    L=(n+d)*i - 2*sum_{u<i} popcount(u). At the right it is L+e
    where e=d+n-2*popcount(i). The exact top is max(L,L+e)
    plus (2/3)*2^(-abs(e)). Compute popcount sums by even/odd
    pairing. This tree carries neither the signed residual nor the
    survivor decisions of the digit recurrence.
    """
    d,k=start
    b=2*len(word)
    target=(k<<b)+int(word,4)
    layer=[(0,0,())]  # i, sum of earlier popcounts, return times
    assert b
    for n in range(1,b+1):
        rem=b-n
        integer=target>>rem
        nxt=[]
        for i,s,returns in layer:
            s2=2*s+i
            for t,pop in ((2*i,s2), (2*i+1,s2+i.bit_count())):
                left=(d+n)*t-2*pop
                e=d+n-2*t.bit_count()
                lo=left+min(0,e)
                hi=left+max(0,e)
                if integer<lo or integer>hi:
                    continue
                if integer==hi:
                    residue=target-(integer<<rem)
                    if residue and (rem<=abs(e) or 3*residue>=2<<(rem-abs(e))):
                        continue
                times=returns+((n,) if e==0 else ())
                if rem:
                    nxt.append((t,pop,times))
                else:
                    # k == |e| means part only of the final open tail works
                    nxt.append(((abs(e),integer-lo),times))
        layer=nxt
    return Counter(layer)

def one(s,w,t):
    observed=count(s,w)
    assert observed==Counter({(t,()):1}), (s,w[:30],observed,t)
    assert 0<=t[1]<t[0]

def tables():
    assert (len(ROOT),len(START))==(143,128)
    for r in [0,1]:
        value=(int(ROOT,4)+r)*10**40//(4**len(ROOT))
        assert str(value).encode() in doc
    for s,w,t in [
        (A,'1',A),(A,'0110001',(10,1)),((10,1),'0'*26,(16,14)),
        ((16,14),'0'*5,(16,14)),((16,14),'1'*5,(10,7)),
        ((10,7),'1',(10,7)),((10,7),'0000',Y[2]),(Y[2],'0000',Y[2]),
        (Y[2],'1001110'+'1'*9,(10,7)),((10,7),'000',Y[1]),(Y[1],'0000',Y[1]),
        (A,'00100',S),(S,'100011000',Y[0]),(S,'0',S),
        (Y[0],'100',Y[0]),(Y[0],'1100',Y[0]),(Y[0],'1111100',Y[0]),
        (Y[2],'11',(10,7)),(Y[0],'111',(10,7)),((10,7),'00',Y[0]),
        ((10,7),'03',(10,5)),((10,5),'111',(8,3)),((8,3),'1',(8,3)),
        ((8,3),'2',(8,4)),((8,4),'0',S)]:
        one(s,w,t)
    for i,y in enumerate(Y):
        one(y,'0',Y[(i+1)%4])
        one(y,'1'*9,(10,7))
    assert count(Y[0],START)==Counter({((136,0),()):1,((138,138),()):1})
    assert count((0,0),ROOT)==Counter({((136,0),()):2,((138,138),()):2})
    print('Short words, initial witnesses, interval bounds OK')

def activation(m,others):
    P=lcm(*others)
    g=gcd(P,m)
    assert g<m
    t=2*g
    b=2*max([m,*others])
    ell=next(j for j in range(b,b+lcm(2*P,2*m)) if (j+1)%(2*P)==0 and (j+1+t)%(2*m)==0)
    start='3'+'1'*ell+'2'
    end='1'*(m+t)+'0'*m if t<m else '0'*(m-1)
    return start,end

def check_activation():
    cases=0
    for m in range(3,49):
        for g in range(1,m):
            if m%g:continue
            # A CRT representative sharing this gcd
            i=g*(m+1)
            start,end=activation(m,[i])
            d=4**m
            assert count(D(m),start+end)==Counter({((d,0),()):1,((d+2,d+2),()):1})
            one(D(i),start,D(i))
            cases+=1
    print('Activation before long zero run:',cases)
    # The preceding sweep also exercises the unused boundary t=m.
    for m,others in [(3,[5,7]),(4,[3,6]),(5,[3,7]),(6,[3,5]),(7,[3,5])]:
        start,end=activation(m,others)
        d=4**m
        w=start+end+'0'*(d//2+1)+'1'
        hit=2*len(w)-2
        assert count(D(m),w)==Counter({((2*d+4,1),()):1,(A,(hit,)):2})
        for i in others:
            one(D(i),w,(4**i,K(i)+1))
        print('Entire activation: m =',m,'; hit =',hit,'; three exits OK')
    start,end=activation(3,[])
    # Negative controls distinguish too short / correct / too long
    results=[count(D(3),start+end+'0'*n+'1') for n in [32,33,34]]
    assert [sum(r.values()) for r in results]==[1,3,5]
    print('Controls, -1 / correct / +1 quaternary zero:',[sum(r.values()) for r in results])
    # When i is greater than this suffix length, old endpoint is not K_i+1
    start,end=activation(3,[47])
    tail=end+'0'*33+'1'
    assert len(tail)<47 and int(tail,4)!=1
    one(D(47),start+tail,(4**47,K(47)+int(tail,4)))
    print('Longer old memory example: surviving offset =',int(tail,4))

def single(n):
    E=4**n
    return [('1'+'0'*n,E-2,1),('11'+'0'*(n-1),5*E//4-2,1),
            ('11111'+'0'*(n-3),(341*E//64-2)//3,1),
            ('1'+'0'*4+'1'+'0'*(n-3),(4**(n+2)+4**(n-3))//5-2,2)]

def complete_single():
    # Entire single ramp from the root. Tests n=4..6 without ever
    # reinitialising the horizontal tree at segment boundaries.
    h=136
    body=ROOT
    for N in range(5,8):
        for step,(w,d,l) in enumerate(single(N-1)):
            z=(d-h)//2-(len(w)-l)
            assert z>=0
            body+='0'*z+w
            h=d-(2 if step==2 else 0)
        Z=(4**N-2*N-h)//2
        word=body+'0'*Z+'1'*(2*N-1)+'03'+'1'*(N-1)+'2'
        assert count((0,0),word)==Counter({(D(N),()):2})
        print('Single ramp from original root: N =',N,'; bits =',2*len(word),'; two exits OK')

def dual():
    # Verify all phase classes with fresh overlap decisions. Also check
    # the high tail using the exact slope d-2(L-l) before w, so that the
    # possibly huge leading zero run need not be expanded.
    h=2*4**36+2*36+2*6+2
    y=1
    for n in range(36,60):
        for b in range(4):
            if n==36 and b<3:continue
            i,j=(n+(-1,-2,0,1)[b])%4,(n+(0,-1,2,1)[b])%4
            L=n+(1,1,2,3)[b]
            r=(1,1,3,5)[b]
            a,t={1:(6,2),3:(4,3),5:(8,1)}[r]
            v=('0'*(a-i)+'1'*t).ljust(11,'0')
            w=('1'*(1,2,5,1)[b]).ljust(L-11,'0')+v
            q=int(w,4)
            l=2 if r==5 else 1
            d=(q-2)//r if r!=5 else q//5-2
            o=d-2 if r==3 else d
            z=(d-h)//2-L+l
            assert (z+y)%4==0 and 0<2*z+1<h+2
            assert d==h+2*(z+L-l)
            one(Y[0],w,Y[j])
            assert count((h+2*z,0),w)==Counter({((o,0),()):1,((o+2,o+2),()):1})
            h,y=o,j
    print('Dual ramp: 93 phases, independently checked low and high paths OK')

def load():
    total=0
    for i in range(3,13):
        # Every possible offset of length i with trailing zero.
        for n in range(1<<(i-1)):
            x=int(format(n,'b')+'0',4)
            one((4**i,K(i)+x),'3'+'1'*(2*i-1)+'2',D(i))
            total+=1
    for N in [8,12,14,16,20,24,32]:
        R=lcm(N,6,10)-1
        w='1'*(2*N-1)+'03'+'1'*R+'20'
        one((4**N-2*N,0),w,D(N))
        for i in [3,5]:
            one(D(i),w,D(i))
        for p in Y:
            one(p,w,S)
    print('Old-offset cases:',total,'; simultaneous reloads: 7, OK')

if __name__=='__main__':
    appendix()
    tables()
    check_activation()
    complete_single()
    dual()
    load()
