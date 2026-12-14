"""Survey the local decomposition for all reduced non-dyadic rational levels.

One JSON line per denominator, flushed immediately. Exceptional entries are
[p, total number of local classes, number of uncountable local classes].
Rows with finite global level sets are counted in the summaries.
"""
import argparse
import json
from collections import Counter
from math import gcd
from pathlib import Path

from local_level_graph import classify_many, kind


def main():
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("max_q", type=int)
    cli.add_argument("output", type=Path)
    cli.add_argument("--band",type=int,default=2048)
    cli.add_argument("--budget",type=int,default=400000)
    args = cli.parse_args()
    done = set()
    if args.output.exists():
        for line in args.output.read_text(encoding="utf8").splitlines():
            r = json.loads(line)
            assert r["q"] not in done and (r["band"],r["budget"]) == (args.band,args.budget)
            done.add(r["q"])
    with args.output.open("a",encoding="utf8") as out:
        for q in range(3,args.max_q+1):
            if q in done or not q & (q-1):
                continue
            ps = [p for p in range(1,2*q//3+1) if gcd(p,q)==1]
            rows = classify_many(ps,q,args.band,args.budget)
            counts = Counter(kind(total)+"/"+kind(unbounded) for total,unbounded in rows)
            examples = [[p,total,unbounded] for p,(total,unbounded) in zip(ps,rows)
                        if unbounded or not isinstance(total,int)]
            record = dict(q=q,band=args.band,budget=args.budget,counts=dict(counts),
                          max_finite_local_count=max((t for t,u in rows if isinstance(t,int)),default=0),
                          max_finite_uncountable_local_count=max((u for t,u in rows if isinstance(u,int)),default=0),
                          exceptional=examples)
            out.write(json.dumps(record,separators=(",",":"))+"\n")
            out.flush()
            if q%100==0:
                print("completed",q,flush=True)


if __name__ == "__main__":
    main()
