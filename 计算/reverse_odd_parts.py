"""Uncountable Takagi fibers for every dyadic multiple of a fixed odd part.

Let r be odd and P_r be the uncountable reduced numerators on denominator r.
For r=1 take P_r empty since the sole integer level in the range is 0.
Start at (0,j), j in P_r, and close backwards over integer states. The two
possible predecessors of (d,v) are (d-1,v/2) and (d+1,(v+r*(d+2))/2).
Every integral predecessor is admissible: prepending the indicated bit to
a solution at the target produces a solution at the predecessor.

For y=p/(r*2**h), after exactly h digits U its state is
(D(U),p-r*A(U)) in units of 1/r. If that state lies in the backward closure,
adjoin a path to an uncountable ordinary root. Conversely, a global
uncountable level contains a local uncountable level (Allaart, correction,
Theorem 7, https://arxiv.org/pdf/1306.0167). It has infinitely many returns
to zero slope. Its suffix at any return after h digits has infinitely many
later returns and hence belongs to an uncountable local level. The state
there must be (0,j) for some j in P_r. Therefore membership at depth h is
necessary and sufficient. No bound on h or on the height of a deterministic
forward excursion is assumed. This inference about the odd part is a
deduction for the present project.

This program records counts of complete inverse closures and finite
symbolic certificates for two infinite closures. A size or slope cutoff is
reported as unresolved. The full census of ordinary roots on r<=1023 is an
input, with its supplemental checks. The membership query uses exactly h
levels of forward binary prefixes and merges identical states.

Limits of a finite arithmetic description for r=49 and r=225
------------------------------------------------------------
The certificates below also rule out a Presburger definition of the pairs
(h,p) for which p/(r*2**h) is reduced and has an uncountable level set.
Write b,t,c,w,V for base_d, positive_tail, common_intercept, toward_base and
base_to_intercept. For large D=b (mod delta), X+(D)=(D,c+r*t*D) is in the
inverse closure: the affine block w takes X+(D+delta) to X+(D). In contrast
X-(D)=(D,c+r*(1-t)*D) has a unique outward rational tail 1-t, because its
period has positive drift and every phase stays beyond the branch strip.
Both share X(0)=(0,c), whether or not the positive line at D=0 lies in it.

Given any modulus M use arbitrarily large multiples D of 2*M*2**len(U).
Here U=w**j followed by V for r=49 (j odd), and U is digit 0 followed by
w**j and V for r=225. At D=0 inverse prefixing by U is integral, by the
displayed paths and the inward line. The resulting ordinate v0 at D=0 is
100+35*j, or (902+420*j)/2, both odd. For either line, inverse prefixing
sends X(D) to the state
    (h,p) = (D-D(U), v0 + D*(r*t_choice + r*int(U,2))/2**len(U)).
Thus both outputs have the same residue modulo 2*M, with p odd and coprime
to r. Their forward prefix U is unique for sufficiently large D: all slopes
stay above the branching strip. One tilted fiber is uncountable and the
other has exactly one point.

As D grows, the limiting direction p/h on either line is
r*(int(U,2)+t_choice)/2**len(U). Before the optional leading zero this is
r*(t + 2**(-j*len(w))*((int(V,2)+t_choice)/2**len(V) - t)).
For both choices the difference in parentheses has the same strict sign,
since 2**len(V)*t-int(V,2) is strictly outside their interval. As j increases,
the two distinct directions approach r*t from the same side (or r*t/2 if U
has the additional leading zero). In particular they eventually lie strictly
between the same two directions of any prescribed finite collection.

Both pairs have 0<p<r*h for large D. On [2**(-l),2**(1-l)], for 2<=l<=h,
the first l terms of T(x) sum to (l-2)*x+2**(1-l)>=l/2**l>=h/2**h.
By reflection all roots at the ordinary level p/(r*2**h) lie in the two
outermost h-digit cylinders. Therefore the two tilted conclusions give
respectively continuum and exactly two ordinary preimages. A finite Boolean
combination of linear inequalities and congruences cannot distinguish both
families: use the common modulus M, take the adjacent directions just
constructed, then take D large enough for every inequality to have its
limiting sign. Quantifier elimination for Presburger arithmetic reduces
any Presburger formula to such a combination (Haase, A Survival Guide to
Presburger Arithmetic, Sections 3-4). This obstruction concerns that
language; it gives no general noncomputability conclusion.
"""
import argparse
import json
from collections import deque
from fractions import Fraction
from functools import lru_cache
from math import gcd
from pathlib import Path

from rational_level_graph import children
from verify_drift_rays import classify, ray_candidates


def base_positives(directory):
    roots = {1: set()}
    for name in ['有理高度普查_q160.jsonl', '有理高度普查_q161至1024.jsonl']:
        with (directory / name).open(encoding="utf-8") as records:
            for line in records:
                record = json.loads(line)
                r = record['q']
                if r % 2 == 1:
                    if r in roots:
                        raise ValueError("Repeated baseline denominator.")
                    roots[r] = {p for p, kind, _, _, _ in record['rows'] if kind == "continuum"}
    with (directory / '有理高度普查_q1024边界复核.jsonl').open(encoding="utf-8") as records:
        for line in records:
            record = json.loads(line)
            r = record['q']
            if r % 2 == 1:
                for p, kind, _, frontier in record['rows']:
                    if frontier or kind == "unresolved":
                        raise ValueError("Root census still has a frontier.")
                    if kind == "continuum":
                        roots[r].add(p)
    return roots


def pack(d, v, r, band):
    # The normalized ordinate is in [0,r*|d|+2r/3].
    stride = (band + 2) * r + 1
    return (d + band) * stride + v - r * min(0, d)


def backward_closure(r, roots, budget, band):
    return backward_states(r, [(0,p) for p in sorted(roots)], budget, band)


def backward_states(r, seeds, budget, band):
    queue = deque(sorted(set(seeds)))
    seen = {pack(d, v, r, band) for d, v in queue}
    peak = 0
    while queue:
        d, v = queue.popleft()
        for e, numerator in ((d - 1, v), (d + 1, v + r * (d + 2))):
            if numerator % 2:
                continue
            w = numerator // 2
            peak = max(peak, abs(e))
            if abs(e) > band:
                return seen, peak, False
            code = pack(e, w, r, band)
            if code not in seen:
                if len(seen) >= budget:
                    return seen, peak, False
                seen.add(code)
                queue.append((e, w))
    return seen, peak, True


def apply_word(state, r, word):
    for bit in word:
        options = dict(children(state, r))
        state = options[int(bit)]
    return state


def infinite_certificate(r, roots):
    data = {
        49: (2, 30, Fraction(5, 7), "101", "11", "101110", 8, 0),
        225: (4, 62, Fraction(14, 15), "1110", "1111", "11101101", 32, 1),
    }
    if r not in data:
        return None
    base_d, intercept, t, period, to_root, to_intercept, p, extra_zeros = data[r]
    complement = 1 - t
    delta = period.count("1") - period.count("0")
    slope = int(r * t)
    assert delta > 0 and slope == r * t
    base = (base_d, intercept + slope * base_d)
    step = (delta, slope * delta)
    d, v = base
    e, u = step
    assert p in roots and apply_word(base, r, to_root) == (0, p)
    assert apply_word((d + e, v + u), r, period) == base
    assert (2**len(period) - 1) * u == r * e * int(period, 2)
    assert apply_word(base, r, to_intercept) == (0, intercept)
    projection = 2**len(to_intercept)*t - int(to_intercept, 2)
    assert projection < min(t, complement) or projection > max(t, complement)
    # Independently verify the rational values at the two mirrored slopes.
    residue, s = t.numerator, t.denominator
    tower = 0
    for _ in period:
        tower = 2*tower + min(residue, s-residue)
        residue = (2*residue) % s
    assert residue == t.numerator
    assert r*Fraction(2*tower, s*(2**len(period)-1)) == intercept
    return {"base": base, "step": step, "toward_base": period,
            "base_to_positive_root": to_root, "positive_root": p,
            "positive_tail": str(t), "negative_tail": str(complement),
            "common_intercept": intercept, "base_to_intercept": to_intercept,
            "projection": str(projection), "extra_leading_zeros_for_odd_numerator": extra_zeros}


def phase_states(p, q):
    scale = q & -q
    h = scale.bit_length() - 1
    r = q // scale
    if h >= 2 and 0 < p < r*h:
        # T >= h/2**h outside the two outermost depth-h cylinders.
        return {(h,p),(-h,p-r*h)}
    states = {(0, p)}
    while q % 2 == 0:
        layer = set()
        for state in states:
            for _, (d, w) in children(state, q):
                assert w % 2 == 0
                layer.add((d, w // 2))
        states = layer
        q //= 2
    return states


@lru_cache(maxsize=None)
def at_branch(r, d, v):
    if d < 0:
        return at_branch(r, -d, v-r*d)
    # Reflection supplies the matching half; for d>=2 the central-interval
    # lower bound h/2**h applies because v/r<d at every branching state.
    assert d < 2 or v < r*d
    height = Fraction(v, r*2**d)
    answer = classify(height.numerator, height.denominator, 2048, 100000)
    if answer["frontier"]:
        return None
    return answer["kind"] == "continuum"


def certified_barrier(r, directory):
    path = directory / '奇部49及225_262144层越界证书.jsonl'
    if not path.exists():
        return 0
    with path.open(encoding="utf-8") as lines:
        for line in lines:
            certificate = json.loads(line)
            if certificate['odd_part'] == r and not certificate['undecided']:
                return certificate['height']
    return 0


def exceptional_membership(r, h, states, step_limit, directory):
    # A certified excursion barrier ensures eventual termination after h
    # normalized digits. With no certificate, preserve unresolved outcomes.
    known_closed = h <= certified_barrier(r, directory)
    lines = []
    for ray in ray_candidates(r):
        den = ray.coordinate.denominator * ray.height.denominator
        a = r * ray.coordinate.numerator * ray.height.denominator
        b = r * ray.height.numerator * ray.coordinate.denominator
        lines.append((den, a, b, ray.delta, (r-1).bit_length()+ray.margin))
    memo = {}
    unknown = False
    for start in states:
        visited = set()
        state = start
        while True:
            if state in memo:
                answer = memo[state]
                break
            if state in visited:
                answer = False
                break
            if not known_closed and len(visited) >= step_limit:
                answer = None
                break
            visited.add(state)
            d, v = state
            if any(d*delta > 0 and abs(d) >= guard and den*v == a*d+b
                   for den,a,b,delta,guard in lines):
                answer = False
                break
            next_states = list(children(state,r))
            if len(next_states) == 2:
                answer = at_branch(r,d,v)
                break
            ((_,state),) = next_states
        if answer is True:
            return True
        if answer is None:
            unknown = True
        else:
            for state in visited:
                memo[state] = False
    return None if unknown else False


def membership(height, roots, budget, band, step_limit, directory):
    p, q = height.numerator, height.denominator
    if not 0 <= 3*p <= 2*q:
        return False
    r = q // (q & -q)
    h = (q & -q).bit_length()-1
    if r not in roots:
        raise ValueError("Ordinary roots for this odd part are absent.")
    if not roots[r]:
        return False
    # At an even return time n>=h we must have j=2**(n-h)*p (mod r).
    compatible = set()
    for j in roots[r]:
        a = j
        while a not in compatible:
            compatible.add(a)
            a = (4*a) % r
    if (p*pow(2,-h,r)) % r not in compatible:
        return False
    states = phase_states(p,q)
    if infinite_certificate(r, roots[r]):
        return exceptional_membership(r,h,states,step_limit,directory)
    closure, _, closed = backward_closure(r, roots[r], budget, band)
    if not closed:
        return None
    return any(abs(d) <= band and pack(d, v, r, band) in closure for d, v in states)


def survey(roots, max_r, budget, band):
    rows = []
    for r in range(1, max_r + 1, 2):
        ps = roots[r]
        certificate = infinite_certificate(r, ps)
        if certificate:
            rows.append({"r": r, "kind": "infinite_closure", "root_count": len(ps),
                         "certificate": certificate})
            continue
        seen, peak, full = backward_closure(r, ps, budget, band)
        rows.append({"r": r, "kind": ("empty" if full and not seen else "finite" if full else "unresolved"),
                     "root_count": len(ps), "states": len(seen), "max_abs_slope": peak})
    kinds = {name: sum(row['kind'] == name for row in rows)
             for name in ["empty", "finite", "infinite_closure", "unresolved"]}
    return {"max_odd_part": max_r, "budget": budget, "band": band, "counts": kinds,
            "rows": rows}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    target = parser.add_mutually_exclusive_group()
    target.add_argument("--height", type=Fraction)
    target.add_argument("--scaled", type=int, nargs=3, metavar=("P","R","H"),
                        help="Query P/(R*2**H) without writing the long denominator.")
    parser.add_argument("--unique-steps", type=int, default=500000)
    parser.add_argument("--max-r", type=int, default=1023)
    parser.add_argument("--budget", type=int, default=2500000)
    parser.add_argument("--band", type=int, default=1024)
    parser.add_argument("--out", type=Path)
    args = parser.parse_args()
    directory = Path(__file__).resolve().parent
    roots = base_positives(directory)
    if args.scaled is not None:
        p,r,h = args.scaled
        if r <= 0 or r % 2 == 0 or h < 0:
            parser.error("Require positive odd R and nonnegative H.")
        args.height = Fraction(p, r*(1<<h))
    if args.height is not None:
        label = args.scaled if args.scaled is not None else str(args.height)
        result = {"input": label, "uncountable":
                  membership(args.height, roots, args.budget, args.band, args.unique_steps, directory)}
    else:
        if not 1 <= args.max_r <= max(roots) or args.budget < 1 or args.band < 1:
            parser.error("Invalid census range or budget.")
        result = survey(roots, args.max_r, args.budget, args.band)
    if args.out:
        args.out.write_text(json.dumps(result, separators=(',', ':')) + "\n", encoding="utf-8")
        print(json.dumps({k: v for k,v in result.items() if k != "rows"}))
    else:
        print(json.dumps(result))


if __name__ == "__main__":
    main()