"""Independent reflected-coordinate audit of the finite reverse trees.

Checks the closed q<=1023 tables and *every* residual finite tree for
the 17 exceptional odd parts. Does not redo the much larger census.
"""
from collections import defaultdict
from math import gcd
from verify_low_fork_spectrum import read_table

def roots(q):
    # w = q*d - v.  A fork is just below (d-1)*q/2 in these units.
    for d in range(2,q.bit_length()+1):
        a=(d-1)*q
        lo=(a*(3<<d)-q+(6<<d)-1)//(6<<d)
        for w in range(lo,(a+1)//2):
            if gcd(w,q)==1:
                assert 0<(a-2*w)*(3<<d)<=q
                yield d,w

def check(row,omit):
    q=int(row['q'])
    seeds=set(roots(q))
    skip={(d,q*d-v) for d,v in omit}
    assert skip<=seeds
    stack=list(seeds-skip)
    assert len(stack)==int(row['roots_scanned'])
    target=int(row['visited'])
    n=highest=0
    while stack:
        d,w=stack.pop()
        assert 0<w<q*d
        n+=1
        assert n<=target
        if d>highest: highest=d
        if w%2==0:
            u=(d+1,w//2)
            if u not in seeds:
                stack.append(u)
        if d>1 and (w+d)%2==0:
            t=(d-1,(w+q*(d-2))//2)
            if t not in seeds:
                stack.append(t)
    assert n==target and highest==int(row['max_d'])
    return n

def main():
    disabled=defaultdict(set)
    for r in read_table('例外奇部首分岔标签.csv'):
        if int(r['ray_d']):
            disabled[int(r['q'])].add((int(r['d']),int(r['v'])))
    small=[r for r in read_table('正内点分岔逆图_8191.csv') if int(r['q'])<=1023 and r['status']=='closed']
    assert len(small)==508
    assert sum(check(r,()) for r in small)==3491770
    print('small closed forests OK',flush=True)
    total=0
    for row in read_table('删除无界首分岔后的逆图.csv'):
        q=int(row['q'])
        n=check(row,disabled.pop(q))
        print(q,n,flush=True)
        total+=n
    assert not disabled and total==40657771
    print('all remaining exceptional trees OK')

if __name__=='__main__':
    main()
