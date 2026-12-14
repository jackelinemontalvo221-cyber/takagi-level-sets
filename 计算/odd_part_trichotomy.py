"""Trichotomy for dyadic multiples of a fixed nontrivial odd denominator.

Only finitely many lattice states branch. For positive slope d a branch
requires 0<2v-r*(d+1)<=2*r/(3*2**(d+1)); reflect for negative slopes.
Until the first branch there is a unique path. A tilted fiber is therefore
a singleton or the copy of the fiber at its first branching state. For
d>=2, every such state has 0<v/r<d; T(x)>=d/2**d on the central interval
[2**(-d),1-2**(-d)]. Thus its two reflected copies comprise the entire fiber
at v/(r*2**d). For d=1 the left and the right half already cover [0,1].
This allows the ordinary forward graph to certify every nonzero branch.

If an ordinary level has countably infinitely many preimages, one of its
finitely many depth-h tilted fibers does, and that fiber reaches a countably
infinite branch. Conversely reaching such a branch gives at least countably
many preimages. Therefore, after independently excluding continuum, we need
only test membership at depth h in the reverse closure of all countably
infinite branching states. The q=1 dyadic endpoint convention is separate.
"""
import argparse
import json
from collections import Counter, defaultdict
from fractions import Fraction
from math import gcd
from pathlib import Path

from rational_level_graph import children
from resolve_survey_frontier import resolve_denominator
from reverse_odd_parts import backward_states, base_positives, membership, pack, phase_states


def ordinary(directory):
    data = {}
    for name in ('有理高度普查_q160.jsonl','有理高度普查_q161至1024.jsonl'):
        with (directory / name).open(encoding='utf-8') as records:
            for line in records:
                row = json.loads(line)
                if row['q'] % 2:
                    data[row['q']] = {p:(kind,n,bool(f)) for p,kind,n,_,f in row['rows']}
    with (directory / '有理高度普查_q1024边界复核.jsonl').open(encoding='utf-8') as records:
        for line in records:
            row = json.loads(line)
            if row['q'] % 2:
                data[row['q']].update({p:(kind,n,f) for p,kind,n,f in row['rows']})
    return data


def positive_slope_targets(r):
    byq = defaultdict(lambda: defaultdict(list))
    for d in range(1,(r-1).bit_length()+1):
        k = r*(d+1)
        largest_difference = (2*r)//(3*(1<<(d+1)))
        for v in range(k//2 + 1, (k+largest_difference)//2 + 1):
            if gcd(v,r) != 1:
                continue
            assert len(list(children((d,v),r))) == 2 and (d == 1 or v < r*d)
            level = Fraction(v,r*(1<<d))
            byq[level.denominator][level.numerator].append((d,v))
    return byq


def resolve_branches(r, ordinary_rows, budget=3000000, band=1024):
    counts = Counter()
    maximum = 1
    seeds = []
    for p,(kind,n,frontier) in ordinary_rows.items():
        if frontier:
            raise ValueError("Unresolved ordinary root.")
        counts[kind] += 1
        if kind == 'countably_infinite':
            seeds.append((0,p))
        if kind == 'finite':
            maximum = max(maximum,n)
    for q, byp in positive_slope_targets(r).items():
        result = resolve_denominator(q,sorted(byp),2048,300000)
        if result['frontier_states']:
            raise ValueError(f"Unresolved branch census for {r}/{q}.")
        for p,kind,n,_ in result['rows']:
            for state in byp[p]:
                counts[kind] += 1
                if kind == 'countably_infinite':
                    seeds.append(state)
                if kind == 'finite':
                    assert n % 2 == 0
                    maximum = max(maximum,n//2)
    signed = set(seeds)
    signed.update((-d,v-r*d) for d,v in seeds)
    closure, peak, full = backward_states(r,signed,budget,band)
    return {"r": r, "nonnegative_branch_counts": dict(counts), "largest_finite_branch": maximum,
            "countable_branch_states_d_nonnegative": sorted(seeds),
            "countable_reverse_states": len(closure), "reverse_peak": peak, "reverse_closed": full}


def query(p,r,h,records,directory):
    if r < 3 or r%2==0 or h<0 or gcd(p,r)!=1 or (h and p%2==0):
        raise ValueError("Use a reduced P/(R*2**H) with odd R>=3.")
    y = Fraction(p, r*(1<<h))
    if not 0<=3*y<=2:
        return "empty"
    positive = membership(y,base_positives(directory),2500000,1024,500000,directory)
    if positive is True:
        return "continuum"
    if positive is None:
        return "unresolved"
    rec = records[r]
    seeds = {tuple(s) for s in rec['countable_branch_states_d_nonnegative']}
    if not seeds:
        return "finite"
    seeds.update({(-d,v-r*d) for d,v in seeds})
    closure, _, closed = backward_states(r,seeds,3000000,1024)
    if not closed:
        return "unresolved"
    at_h = phase_states(y.numerator,y.denominator)
    return "countably_infinite" if any(abs(d)<=1024 and pack(d,v,r,1024) in closure for d,v in at_h) else "finite"


def main():
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--records",type=Path,required=True)
    cli.add_argument("--scaled",type=int,nargs=3,metavar=("P","R","H"))
    args=cli.parse_args()
    directory=Path(__file__).resolve().parent
    existing={}
    if args.records.exists():
        with args.records.open(encoding='utf-8') as rows:
            for line in rows:
                row=json.loads(line)
                if row['r'] in existing:
                    raise ValueError("Repeated odd part.")
                existing[row['r']]=row
    if args.scaled:
        print(query(*args.scaled,existing,directory))
        return
    source=ordinary(directory)
    with args.records.open('a',encoding='utf-8',newline='\n') as sink:
        for r, levels in sorted(source.items()):
            if r not in existing:
                row=resolve_branches(r,levels)
                sink.write(json.dumps(row,separators=(',',':'))+'\n')
                sink.flush()
                existing[r]=row
    print(json.dumps({"odd_parts":len(existing),
                      "can_be_countably_infinite":[r for r,k in sorted(existing.items())
                                                  if k['countable_branch_states_d_nonnegative']],
                      "reverse_unresolved":[r for r,k in existing.items() if not k['reverse_closed']],
                      "largest_reverse":max((k['countable_reverse_states'],r) for r,k in existing.items())}))


if __name__ == '__main__':
    main()