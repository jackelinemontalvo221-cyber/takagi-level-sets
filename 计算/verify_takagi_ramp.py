"""Exact checks for the 01-ramp lemma. Python >= 3.10, run with -B, without -O."""
from verify_allaart_counterexample import signed, hits

if not __debug__:
    raise RuntimeError('Run with assertions enabled')
Y = ((10,2), (12,8), (12,6), (12,10))
A = (2,1)
S = (8,6)
START = '01000110000111010100001010111000010111010011110001110010111011100100000000001000101001110101110000101010011000000001010101111000'
P = ('1','11','11111','1')
T = ('100011000','11000010011010','11111000100101110','100011000')
ROUTE = (1,1,3,5)
SIZE = (1,1,2,3)
TAIL = (1,1,1,2)

def bits(w):
    return ''.join(format(int(c), '02b') for c in w)

def exact(s,w):
    b = bits(w)
    return sorted((abs(e),v-min(e,0),hits(s[0],len(b),x))
                  for x,(e,v) in signed(b,s).items())

def single(s,w,t):
    assert exact(s,w) == [(*t,())], (s,w,t)

def g(s,c):
    d,k = s
    assert c in (0,1) and 0 <= k < d and not d%2
    q = 4*k+c
    if q < d+2: return d+2,q
    if q < 2*d+2: return d,q-d-2
    if q < 3*d+2: return d,q-2*d-2
    return d-2,q-3*d-2

def strict(s,w):
    for a in w:
        s = g(s,int(a))
        if s[1]==0:
            return None
    return s

def lookup():
    table = {}
    for i,s in enumerate(Y):
        for u in range(2048):
            w = format(u,'011b')
            a = int(w,4)
            if a%8: continue
            t = strict(s,w)
            if t not in Y: continue
            for r in (1,3,5):
                table.setdefault((i,Y.index(t),r,a%r),w)
    for r in (1,3,5):
        keys = [(i,j,r,z) for i in range(4) for j in range(4) for z in range(r)]
        for i,j,R,z in keys:
            w = table[i,j,R,z]
            assert int(w,4)%8 == 0 and int(w,4)%R == z
            single(Y[i],w,Y[j])
        print('suffixes r =',r,':',len(keys))
    return table

def step_pulse(h,n,b,table,entry=False):
    # Returns a description of the step, not the (very long) initial zeros.
    r,L,t = ROUTE[b],n+SIZE[b],TAIL[b]
    p = T[b] if entry else P[b]
    u = p.ljust(L-11,'0')
    assert len(u) == L-11
    low = S if entry else Y[0]
    i = Y.index(exact(low,u)[0][:2])
    single(low,u,Y[i])
    next_L = n+(b==3)+SIZE[(b+1)%4]
    next_t = TAIL[(b+1)%4]
    # d mod 8 is 2 for r=3 and 6 otherwise.
    out_res = 0 if r==3 else 6
    next_res = 2 if ROUTE[(b+1)%4]==3 else 6
    j = (next_L-next_t-(next_res-out_res)//2)%4
    target = 2 if r==3 else 0
    w = u+table[i,j,r,(target-int(u,4)*4**11)%r]
    q = int(w,4)
    d = q//5-2 if r==5 else (q-2)//r
    out = d-2*(r==3)
    z = (d-h)//2-L+t
    assert d%8 == (2 if r==3 else 6) and q%r == target and 2*z+1 < h+2 and z>0
    assert q//(4**t)<d-2*L
    single(low,w,Y[j])
    # Explicit horizontal word ends with 01, 11, or 01 01 as appropriate.
    assert q == (5*(d+2) if r==5 else r*d+2)
    return z,w,out,j

def verify():
    single(A,'00100',S)
    single(S,'100011000',Y[0])
    assert len(START)==128
    assert strict(Y[0],START[:-1]) is not None
    assert exact(Y[0],START) == [(136,0,()),(138,138,())]
    for i,s in enumerate(Y):
        single(s,'0',Y[(i+1)%4])
        single(s,'1'*9,(10,7))
    single((10,7),'1',(10,7))
    single((10,7),'03',(10,5))
    single((10,5),'111',(8,3))
    single((8,3),'1',(8,3))
    single((8,3),'20',S)
    single(S,'0',S)
    for p in P:
        single(Y[0],p+'00',Y[0])
    for p in T:
        assert len(exact(S,p))==1 and exact(S,p)[0][:2] in Y
    print('Starting and ending words verified')
    table = lookup()
    for b0 in range(4):
        n0=36
        h=(4**n0)*[3,11,15,25][b0]//[4,10,10,10][b0]
        h-=h%2
        old=None
        for n in range(n0,48):
            for b in range(b0 if n==n0 else 0,4):
                z,w,h,j=step_pulse(h,n,b,table,entry=(old is None))
                if old is not None: assert (old+z)%4==0
                old=j
    print('Four entry phases followed through scale 47')
    for N in range(5,18):
        d=4**N
        w='1'*(2*N-1)+'03'+'1'*(N-1)+'2'
        single((d-2*N,0),w,(d,(d+2)//3))
    print('Loading for N=5..17: OK')

if __name__=='__main__':
    verify()
