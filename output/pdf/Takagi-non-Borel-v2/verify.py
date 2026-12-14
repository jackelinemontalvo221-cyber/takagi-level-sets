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
row = re.compile(r'^\((\d+),(\d+)\) & '
                 r'\$\\w\{([0-3]+)\}\$ & \$\\w\{([0-3]+)\}\$ & '
                 r'\((\d+),(\d+)\) ',re.M)
rows = row.findall(tex.split(r"\appendix",1)[1])
assert len(rows)==29, len(rows)
ROOT='1'+'00100'+'100'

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

def check_intermediate(start,w,t):
    """Confirm all temporary branches mentioned just before Table 2."""
    expected={
        (A,'0110001'):[(2,4),(8,14)],
        (A,'00100'):[(2,6)],
    }.get((start,w),[])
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
    assert not extra

def appendix():
    for a,b,w,t,x,y in rows:
        start=(int(a),int(b))
        target=(int(x),int(y))
        assert len(t)==len(w)
        check_intermediate(start,w,t)
        expected=[(*target,bits(t),())]
        assert Counter(signed(start,w))==Counter(expected), (start,w,t)
        # Independent range calculation, without the address column.
        assert count(start,w)==Counter(((d,k),r) for d,k,_,r in expected)
        # Check the displayed address directly by the endpoint formula.
        n=2*len(w)
        X=int(t,4)
        S_n=sum(min(X%(1<<j),(-X)%(1<<j)) for j in range(1,n+1))
        d,k=start
        assert (d+n-2*X.bit_count(),(k<<n)+int(w,4)-d*X-S_n)==target
    print('Appendix: all 29 short rows verified by three calculations')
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
    for s,w,t in [
        (A,'1',A),(A,'0110001',(10,1)),((10,1),'0'*26,(16,14)),
        ((16,14),'0'*5,(16,14)),((16,14),'1'*5,(10,7)),
        ((10,7),'1',(10,7)),((10,7),'0000',Y[2]),(Y[2],'0000',Y[2]),
        (Y[2],'1001110'+'1'*9,(10,7)),((10,7),'000',Y[1]),(Y[1],'0000',Y[1]),
        (A,'00100',S),(S,'0',S),
        (Y[0],'100',Y[0]),(Y[0],'1100',Y[0]),
        (Y[2],'11',(10,7)),((10,7),'00',Y[0]),
        ((10,7),'03',(10,5)),((10,5),'111',(8,3)),((8,3),'1',(8,3)),
        ((8,3),'2',(8,4)),((8,4),'0',S)]:
        one(s,w,t)
    for i,y in enumerate(Y):
        one(y,'0',Y[(i+1)%4])
        one(y,'1'*9,(10,7))
    print('Auxiliary short words checked')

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

def rows_at(n,dual=False):
    # Derive the required slopes from the actual base-four words.
    words=['1001'+'0'*(n-3) if dual else '1'+'0'*n,
           '11'+'0'*n, '1001'+'0'*(n-1)]
    for r,w,l in zip([1,3,5],words,[1,1,2]):
        q=int(w,4)
        a,b=divmod(q-(0 if r==5 else 2),r)
        d=a-2*(r==5)
        assert not b and d%2==0 and d>=6
        yield w,d,l,d-2*(r==3)

def complete_single():
    h=6
    body=ROOT
    assert count(S,'100')==Counter({((6,0),()):1,((8,8),()):1})
    assert count((0,0),body)==Counter({((6,0),()):2,((8,8),()):2})
    for n in range(2,7):
        starts=[]
        for w,d,l,o in rows_at(n):
            z=(d-h)//2-(len(w)-l)
            assert z>=0 and 2*z+1<h+2
            starts.append(z)
            step='0'*z+w
            assert not count((h+2,h+2),step)
            assert count((h,0),step)==Counter({((o,0),()):1,((o+2,o+2),()):1})
            body+=step
            h=o
        if n==2:
            assert starts==[2,3,10] and h==50
        if n==3:
            assert starts==[3,18,47] and len(body)==119 and h==206
            a,b=[(int(body,4)+r)*10**40//(4**119) for r in (0,1)]
            assert a==b and ('0.'+str(a)) in tex
            print('119 base-four digits give 0.'+str(a)+'... at both endpoints')
        N=n+1
        assert h==13*4**N//16-2
        if N>=5:
            Z=(4**N-2*N-h)//2
            word=body+'0'*Z+'1'*(2*N-1)+'03'+'1'*(N-1)+'2'
            assert count((0,0),word)==Counter({(D(N),()):2})
            print('Complete single path from root, N =',N,'bits =',2*len(word))

def dual():
    # Scaled tests adopt the hypotheses on m, a and H used in Section 5.
    # Skip the long leading run by its closed form. Check both outputs
    # with the exact interval method and all small-state transitions.
    runs=0
    for m in range(36,129,4):
        a=m-2
        h=2*4**m+2*m+2*a+2
        y=1
        for n in range(m,181):
            for k,(w,d,l,o) in enumerate(rows_at(n,True)):
                if n==m and k<2:
                    continue
                z=(d-h)//2-(len(w)-l)
                assert z>=0 and 2*z+1<h+2 and (z+y)%4==0
                j=(n+(-1,2,1)[k])%4
                assert d==h+2*(z+len(w)-l)
                one(Y[0],w,Y[j])
                assert count((h+2*z,0),w)==Counter({((o,0),()):1,((o+2,o+2),()):1})
                h,y=o,j
                runs+=1
            assert h==13*4**n//4-2
    print('Dual path: checked',runs,'steps including each first step and small-state phase')

def next_digit(layer,c):
    # Signed bit recursion without folding. Keep repeated entries as a list.
    for z in (c>>1,c&1):
        out=[]
        for e,k,returned in layer:
            for b in (0,1):
                f=e+1-2*b
                j=2*k+z-(e+1)*b
                if min(0,f)<=j<=max(0,f):
                    out.append((f,j,returned or f==0))
        layer=out
    return layer

def check_final(layer,i,correct):
    # A wrong phase must have no path to D_i, even if a return is allowed.
    states=[(abs(e),k-min(0,e),r) for e,k,r in layer]
    if correct:
        assert states==[(*D(i),False)], (i,states)
    else:
        assert all(t[:2]!=D(i) for t in states)

def phases():
    cases=0
    for i in range(3,13):
        for n in range(1<<(i-1)):
            x=int(format(n,'b')+'0',4)
            layer=next_digit([(4**i,K(i)+x,False)],3)
            for R in range(4*i):
                final=next_digit(layer,2)
                right=(R+1)%(2*i)==0
                check_final(final,i,right)
                check_final(next_digit(final,0),i,right)
                cases+=2
                layer=next_digit(layer,1)
    assert cases==360416
    print('Old indices: all',cases,'tests of the exact criterion passed')
    tests=0
    for N in range(5,33):
        Dn=4**N
        layer=[(Dn-2*N,0,False)]
        for c in '1'*(2*N-1)+'03':
            layer=next_digit(layer,int(c))
        for R in range(4*N):
            right=(R+1)%(2*N)==N
            final=next_digit(layer,2)
            check_final(final,N,right)
            check_final(next_digit(final,0),N,right)
            tests+=2
            layer=next_digit(layer,1)
    print('New indices:',tests,'phase tests passed')

def boundaries():
    # One explicit failure of the upper-candidate bound in Lemma 5.1.
    assert count((6,6),'000100')==Counter({((4,0),(6,)):2,((2,2),(6,)):2})
    for N in range(5,7):
        d=4**N
        low=d//2-N
        low+=low%2
        high=d-2*N
        for h in (low-2,low,low+2,high-2,high):
            z=(d-2*N-h)//2
            word='0'*z+'1'*(2*N-1)+'03'+'1'*(N-1)+'2'
            upper=count((h+2,h+2),word)
            assert bool(upper)==(h<low)
            if upper:
                assert any(h+2 in returns for _,returns in upper)
            one((h,0),word,D(N))
    print('Upper-candidate boundary controls passed')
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

def joint():
    # Exercise the complete word at Z=0. Track every input separately.
    # Scan two full common periods, including tails shorter than i-1.
    cases=[
        (8,[3,5,6,10,12]),  # includes indices larger than N
        (6,[3,4,5]),        # 4 obstructs the simultaneous congruences
        (5,[]),
        (12,[3,5,6,10])
    ]
    for N,old in cases:
        top=4**N-2*N
        expected_period=lcm(N,*(2*i for i in old))
        period=lcm(2*N,expected_period)
        inputs=[((top,0),D(N))]
        for i in old:
            for x in [0,(4**i-1)//3,int(('01'*i)[:i],4)]:
                inputs.append(((4**i,K(i)+x),D(i)))
        assert not count((top+2,top+2),'1')
        for optional in (False,True):
            group=inputs+([(y,S) for y in Y] if optional else [])
            layers=[]
            for source,target in group:
                layer=[(*source,False)]
                for c in '1'*(2*N-1)+'03':
                    layer=next_digit(layer,int(c))
                layers.append((layer,target))
            accepted=[]
            for R in range(2*period):
                ok=True
                for layer,target in layers:
                    out=next_digit(layer,2)
                    if optional:
                        out=next_digit(out,0)
                    if [(abs(e),k-min(0,e),ret) for e,k,ret in out]!=[(*target,False)]:
                        ok=False
                if ok:
                    accepted.append(R)
                layers=[(next_digit(layer,1),target) for layer,target in layers]
            expected=([expected_period-1,3*expected_period-1]
                      if (expected_period//N)%2 else [])
            assert accepted==expected,(N,old,accepted,expected)
        print('Joint check N =',N,'old =',old,'valid R in [0,',2*period,') =',accepted,
              '(with and without small state)')


if __name__=='__main__':
    appendix()
    tables()
    check_activation()
    complete_single()
    dual()
    load()
    phases()
    boundaries()
    joint()
