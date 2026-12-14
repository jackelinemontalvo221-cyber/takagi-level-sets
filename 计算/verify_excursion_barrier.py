"""One finite excursion check for all levels with odd denominator part r
and exponent of 2 at most H. Each row is an outward crossing of slope H.
Uses Brent's exact cycle test; NumPy only batches integer operations.

For a reduced y=p/(r*2**h), after h binary prefix digits a state has form
(d,v/r) with |d|<=h and gcd(v,r)=1. Fixed d admits finitely many integers v.
At a positive barrier H>=ceil(log2(r)), the only crossing uses digit zero,
from (H,v) to (H+1,2v). Except for equality at the rational midpoint, below
the midpoint means 0<2v<r*(H+1). Above it the allowed digit is one: the
overlap width in 2v is at most (2/3)*r*2**(-H-1)<1. The states that come
from negative d are covered by (d,v)->(-d,v-r*d). While d>H write
z=2v-r*(d+1). If z<0, the sole child is (d+1,2v); if z>0, the sole
child is (d-1,z). Returning to the strip or repeating a state closes this
excursion. The optional exact ray-line test stops an outward rational period
using the independent arithmetic and phase criterion in verify_drift_rays.
Equality cannot occur unless r=1. In that case the two children
are (d-1,0) and (d+1,d+1). The former has only 0 for d>1; at positive
slope k the tilted endpoint equation F_k(t)=k shifts by digit 1 until it
reaches (1,1), where one may repeat 01, or exit by 1 to (0,0). All of those
tails are rational. The omitted boundary (H,0) is possible only for r=1,
and has the unique tail zero. Thus a successful barrier certificate makes
the continuation from every |d|<=H finite-state after rational endpoints
are replaced by their displayed normal form. No hypothesis about behavior at
a level first started above the chosen barrier is used.

A finite graph can only encode a countable set of paths if all recurrent
strong components are single directed cycles. Every such path is eventually
periodic, including the explicitly handled rational endpoint paths.
Consequently, if this computation closes, every irrational preimage of any
level with odd part r and binary-exponent h<=H forces a continuum fiber.
This tests all numerators with one run per r. It does not prove termination
for all unbounded H.
"""
from time import perf_counter
import argparse
import json
import numpy as np
from verify_drift_rays import ray_candidates


def certify(r, height, max_steps=500000, chunk=32768):
    if r <= 0 or r % 2 != 1 or height < max(2, (r-1).bit_length()):
        raise ValueError("Use odd positive r and a boundary above the branching strip.")
    if chunk < 1 or max_steps < 1:
        raise ValueError("Require a positive chunk size and positive step limit.")
    if 4*r*(height+max_steps+3) >= np.iinfo(np.int64).max:
        raise ValueError("Requested bounds do not guarantee safe signed 64-bit integers.")
    last = (r * (height + 1) - 1) // 2
    rays = []
    for ray in ray_candidates(r):
        if ray.delta > 0:
            den = ray.coordinate.denominator * ray.height.denominator
            intercept = r * ray.height.numerator * ray.coordinate.denominator
            slope = r * ray.coordinate.numerator * ray.height.denominator
            # This array routine is intended for small odd parts. Check every
            # multiplication used for the optional ray-line comparison.
            limit = height + max_steps + 3
            if max(den*r*limit, intercept+slope*limit) >= np.iinfo(np.int64).max:
                raise ValueError("Ray comparisons exceed safe signed 64-bit integers.")
            rays.append((den, intercept, slope, (r-1).bit_length() + ray.margin))
    returned = midpoint = cycled = drift = unresolved = starts = 0
    max_d = height
    max_steps_used = 0
    unfinished = []
    for a in range(1, last+1, chunk):
        seeds = np.arange(a, min(last + 1, a + chunk), dtype=np.int64)
        w = 2*seeds[np.gcd(seeds, r) == 1]
        d = np.full_like(w, height + 1)
        roots = w.copy()
        start_d, start_w = d.copy(), w.copy()
        power, elapsed, steps = 1, 0, 0
        starts += len(w)
        if len(w):
            max_d = max(max_d, int(d.max()))
        while len(d) and steps < max_steps:
            at_ray = np.zeros(len(d), dtype=bool)
            for den, intercept, slope, guard in rays:
                at_ray |= (d >= guard) & (den*w == intercept + slope*d)
            drift += int(np.count_nonzero(at_ray))
            switch = 2*w - r*(d+1)
            at_middle = (switch == 0) & ~at_ray
            ones = switch > 0
            w = np.where(ones, switch, 2*w)
            d = np.where(ones, d-1, d+1)
            at_home = (d <= height) & ~at_middle & ~at_ray
            at_cycle = (d == start_d) & (w == start_w) & ~at_middle & ~at_home & ~at_ray
            midpoint += int(np.count_nonzero(at_middle))
            returned += int(np.count_nonzero(at_home))
            cycled += int(np.count_nonzero(at_cycle))
            alive = ~(at_middle | at_home | at_cycle | at_ray)
            d, w, roots = d[alive], w[alive], roots[alive]
            if len(d):
                max_d = max(max_d, int(d.max()))
            steps += 1
            elapsed += 1
            if power == elapsed:
                start_d, start_w = d.copy(), w.copy()
                power *= 2
                elapsed = 0
            else:
                start_d, start_w = start_d[alive], start_w[alive]
        max_steps_used = max(max_steps_used, steps)
        unresolved += len(d)
        for seed in roots[:max(0,10-len(unfinished))]:
            unfinished.append(int(seed)//2)
    assert starts == returned + midpoint + cycled + drift + unresolved
    assert midpoint == 0 or r == 1
    return {"odd_part": r, "height": height, "outward": starts,
            "returned": returned, "midpoint": midpoint, "periodic": cycled, "rational_drift": drift,
            "undecided": unresolved, "sample_undecided_v_at_H": unfinished,
            "max_slope_visited": max_d, "max_cycle_test_steps": max_steps_used}


def main():
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--height", type=int, required=True)
    cli.add_argument("--odd-parts", nargs="+", type=int, default=[1,3,5,7])
    cli.add_argument("--max-steps", type=int, default=500000)
    cli.add_argument("--chunk", type=int, default=32768)
    args = cli.parse_args()
    for r in args.odd_parts:
        tic = perf_counter()
        result = certify(r, args.height, args.max_steps, args.chunk)
        result["seconds"] = round(perf_counter()-tic,3)
        print(json.dumps(result), flush=True)


if __name__ == '__main__':
    main()