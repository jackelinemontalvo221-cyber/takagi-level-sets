"""Exact, finite checks for sections 5 and 6. Run Python 3.10+ without -O."""
from collections import Counter
from math import lcm
from verify_allaart_counterexample import signed, hits

if not __debug__:
    raise RuntimeError("Assertions are required.")

def bits(word):
    return ''.join(format(int(c), "02b") for c in word)

def D(m):
    d = 4**m
    return d, (d+2)//3

def B(m):
    d = 4**m
    return d, (d-1)//3

def pulse(m):
    return '3'+'1'*(m-1)+'2'

def row(state, word):
    w = bits(word)
    states = signed(w, state)
    assert all(min(0,e) <= h < max(0,e) for e,h in states.values())
    return Counter(((abs(e),h-min(e,0)),hits(state[0],len(w),i))
                   for i,(e,h) in states.items())

def one(state, word, target):
    assert row(state, word) == Counter({(target,()):1}), (state,word,target)

def next_set(states, digit):
    # Retain endpoint candidates until later digits rule them out.
    for z in map(int, bits(digit)):
        children = set()
        for d,k in states:
            for a in (0,1):
                e,h = d+1-2*a,2*k+z-(d+1)*a
                if min(0,e) <= h <= max(0,e):
                    children.add((abs(e),h-min(0,e)))
        states = children
    return states

def verify():
    for m in range(3,31):
        one(B(m), '1'*(2*m), B(m))
        one(B(m), '1'*(2*m-1)+'2', D(m))
        one(D(m), pulse(2*m), D(m))
        one(D(m), pulse(6*m), D(m))
        one((4**m-2*m,0), '1'*m, B(m))
        one((4**m-2*m,0), '1'*(m-1)+'2', D(m))
    print('168 complete transitions at m=3..30: OK')
    for m in range(3,7):
        d=4**m
        word=pulse(m)+'0'*(m+d//2)+'1'
        expected = Counter({((2*d+4,1),()):1,
                            ((2,1),(4*m+d+2,)):2})
        assert row(D(m),word)==expected
        for i in range(3,m):
            if m%(2*i)==0:
                e,k=D(i)
                one(D(i),word,(e,k+1))
    print('Selective return, times and multiplicities at m=3..6: OK')
    for indices in [(3,), (3,5), (3,5,7,9,11)]:
        L=lcm(*indices)
        for m in indices:
            one((4**m-2*m,0),'1'*(L-1)+'2',D(m))
    # Full forward reachable sets through the common loading prefix for m=3,5.
    t=510
    for prefix in ('','2'):
        s={(2,1)}
        for z in prefix+'0'*t:
            s=next_set(s,z)
        assert {(2*j,0) for j in range(1, t-2 if not prefix else t)} <= s
        for z in '1'*14:
            s=next_set(s,z)
        assert (2,1) in s
        s=next_set(s,'2')
        assert {D(3),D(5)} <= s
        for z in '0100011011011111111':
            s=next_set(s,z)
            assert {4**3,4**5} <= {e for e,h in s if h<e}
    print('Common loading for m=3,5 and scheduled paths through m=11: OK')

if __name__ == "__main__":
    verify()

