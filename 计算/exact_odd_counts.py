"""Exact cardinalities for every binary exponent when the inverse closure
of all branching states is finite. A state outside that closure never has a
choice of next bit, hence has exactly one solution, even if no period for
that solution is known. At every state inside, either it already branches
or its sole continuation eventually reaches a branching state. The first
branch carries the same fiber cardinality as the starting state. A repeated
deterministic vertex before hitting a branch would contradict membership
in the closure. The ordinary non-dyadic input has no dyadic preimages, so
different depth-h binary prefixes count disjoint solutions. Equal state
labels reached by different prefixes must be counted with multiplicity.

For a positive dyadic height, a dyadic preimage makes its global fiber
infinite (Allaart, How large are the level sets of the Takagi function?,
Lemma 2.6). Dyadic ordinates have countable fibers by Proposition 4.5
or by the balanced return certificate. After H digits the residual level
is integral. At nonnegative slope d its ordinate k ranges from 0 to d.
At a boundary k=0 or k=d an endpoint is a dyadic solution. In the interior
the midpoint 2*k=d+1 produces a dyadic solution, and at any other state
the unique next digit preserves the strict interior. A repeated strict
state gives a unique eventually periodic non-dyadic tail. Thus if all
depth-H cylinders give only the latter case, the number of admissible
prefixes counted with multiplicity is exactly the number of points.
The separate excursion certificate covers every H<=4194304; larger
exponents with incomplete orbit tests are reported as unresolved.

For the nontrivial odd-part closure method, no step uses a bound on H. The three infinite closures
listed below all have an explicitly verified inward periodic ray toward an
ordinary root, which is itself a branching state. If their finite count is
not found by direct iteration, the output records that limitation.
"""
import argparse
import json
from collections import Counter
from fractions import Fraction
from functools import lru_cache
from math import gcd
from pathlib import Path

from odd_part_trichotomy import positive_slope_targets
from rational_level_graph import children
from reverse_odd_parts import apply_word, backward_states, pack
from verify_drift_rays import classify


def branches(r):
    result = {(0,p) for p in range(1,2*r//3+1) if gcd(p,r) == 1}
    for byp in positive_slope_targets(r).values():
        for states in byp.values():
            for d,v in states:
                result.add((d,v))
                result.add((-d,v-r*d))
    return result


def infinite(r):
    if r not in (49,225,961):
        return None
    data = {49:(30,35,'101'), 225:(62,210,'1110'), 961:(158,930,'11110')}
    c,a,w = data[r]
    e = w.count('1')-w.count('0')
    assert gcd(c,r) == 1 and len(list(children((0,c),r))) == 2
    assert apply_word((e,c+a*e),r,w) == (0,c)
    assert a*(2**len(w)-1) == r*int(w,2)
    return {"base":[0,c], "step":[e,a*e], "toward_base":w}


@lru_cache(maxsize=None)
def branch_value(r,d,v):
    if d < 0:
        return branch_value(r,-d,v-r*d)
    assert d < 2 or v < r*d
    y = Fraction(v,r*(1<<d))
    row = classify(y.numerator,y.denominator,2048,300000)
    if row["frontier"]:
        raise ValueError("Branch value not certified by configured direct census.")
    if row['kind'] == "finite":
        copies = 2 if d else 1
        assert row['points'] % copies == 0
        return row['points']//copies
    return row['kind']


def dyadic_count(p,h,step_limit=500000):
    if p == 0:
        return 2
    q = 1<<h
    if not 0 < 3*p <= 2*q:
        return 0
    if h >= 2 and 0 < p < h:
        states = Counter({(h,p):1,(-h,p-h):1})
        q = 1
    else:
        states = Counter({(0,p):1})
    while q > 1:
        layer = Counter()
        for state,weight in states.items():
            for _,(d,w) in children(state,q):
                assert w % 2 == 0
                layer[d,w//2] += weight
        states = layer
        q //= 2
    unknown = False
    for d,k in states:
        if d < 0:
            d,k = -d,k-d
        if k in (0,d):
            return "countably_infinite"
        seen = set()
        while (d,k) not in seen:
            if h>4194304 and len(seen)>=step_limit:
                unknown = True
                break
            seen.add((d,k))
            z = 2*k-d-1
            if z==0:
                return "countably_infinite"
            if z<0:
                d,k=d+1,2*k
            else:
                d,k=d-1,z
            assert 0<k<d
    return "unresolved" if unknown else sum(states.values())


def dyadic_survey(hmax):
    if hmax < 0:
        raise ValueError("Require nonnegative maximum exponent.")
    rows = [[0,1,2]]
    for h in range(1,hmax+1):
        q = 1<<h
        rows.extend([p,q,dyadic_count(p,h)] for p in range(1,2*q//3+1,2))
    tally = Counter("finite" if isinstance(value,int) else value for _,_,value in rows)
    return {"maximum_exponent":hmax,"counts":dict(tally),"rows":rows}


def query(p,r,h,budget,band):
    if r == 1:
        if h < 0 or (h and not p%2):
            raise ValueError("Use an odd numerator at positive binary exponent.")
        return dyadic_count(p,h)
    if r<3 or not r%2 or h<0 or gcd(p,r)!=1 or (h and not p%2):
        raise ValueError("Require reduced P/(R*2**H), R odd and greater than one.")
    q = r*(1<<h)
    if not 0 <= 3*p <= 2*q:
        return 0
    if infinite(r):
        # A small-height query can still be certified by the ordinary graph.
        if h <= 12:
            row = classify(p,q,2048,300000)
            if not row['frontier']:
                return row['points'] if row['kind'] == 'finite' else row['kind']
        return "outside_finite_closure_method"
    B = branches(r)
    K,_,closed = backward_states(r,B,budget,band)
    if not closed:
        return "unresolved_closure"
    if h >= 2 and 0 < p < r*h:
        counted = Counter({(h,p):1,(-h,p-r*h):1})
        q = r
    else:
        counted = Counter({(0,p):1})
    while q > r:
        layer = Counter()
        for state,weight in counted.items():
            for _,(e,w) in children(state,q):
                assert w%2 == 0
                layer[e,w//2] += weight
        counted = layer
        q //= 2
    count = 0
    has_countable = False
    for state,weight in counted.items():
        d,v = state
        value = 1
        if abs(d) <= band and pack(d,v,r,band) in K:
            while state not in B:
                ((_,state),) = children(state,r)
            value = branch_value(r,*state)
        if value == 'continuum':
            return value
        if value == 'countably_infinite':
            has_countable = True
        else:
            count += value*weight
    return 'countably_infinite' if has_countable else count


def survey(max_r,budget,band):
    records = []
    for r in range(3,max_r+1,2):
        ray = infinite(r)
        if ray:
            records.append({"r":r,"kind":"infinite","ray":ray})
        else:
            B = branches(r)
            K,d,done = backward_states(r,B,budget,band)
            records.append({"r":r,"kind":"finite" if done else "unresolved",
                            "branch_states":len(B),"closure_states":len(K),"max_abs_slope":d})
    return {"max_r":max_r,"budget":budget,"band":band,"counts":dict(Counter(r["kind"] for r in records)),
            "rows":records}


def main():
    cli = argparse.ArgumentParser(description=__doc__)
    target = cli.add_mutually_exclusive_group()
    target.add_argument("--dyadic-census",type=int)
    target.add_argument("--scaled",nargs=3,type=int,metavar=("P","R","H"))
    cli.add_argument("--max-r",type=int,default=1023)
    cli.add_argument("--budget",type=int,default=2500000)
    cli.add_argument("--band",type=int,default=1024)
    cli.add_argument("--out",type=Path)
    args=cli.parse_args()
    if args.scaled:
        print(json.dumps({"input":args.scaled,"cardinality":query(*args.scaled,args.budget,args.band)}))
    else:
        result = (dyadic_survey(args.dyadic_census) if args.dyadic_census is not None
                  else survey(args.max_r,args.budget,args.band))
        if args.out:
            args.out.write_text(json.dumps(result,separators=(',',':'))+'\n',encoding='utf-8')
            print(json.dumps(result['counts']))
        else:
            print(json.dumps(result))


if __name__ == "__main__":
    main()