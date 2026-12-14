"""Certify nonzero-drift rational rays in signed binary Takagi level graphs.

Examples:
    python verify_drift_rays.py --q 49
    python verify_drift_rays.py --height 25/49
    python verify_drift_rays.py --survey A.jsonl B.jsonl --max-q 314

All pruning tests, certificates and counts are exact. The depth and state
limits leave an explicit unresolved frontier. Powers of two are excluded
because their level sets require a separate convention for dyadic points.

Mathematical justification of the finite candidate list
------------------------------------------------------
These statements are deductions for this project. Let F_d(t)=T(t)+d*t, let
t=a/s be a reduced non-dyadic pure period of length m=ord_s(2), and write
B=2**m, B-1=s*u, k=a*u. If w is the period, put Delta=#0-#1 and
H=B*T(k/B). The Takagi prefix identity yields
    q*F_d(t)=q*[s*(H+d*k)+a*Delta] / (s*s*u).
For a prime l with e=v_l(s)>h=v_l(Delta), the bracket has valuation h.
Integrality forces v_l(q)>=2*e+v_l(u)-h>=2*(e-h). Consequently s divides
Q*Delta, where Q is the largest odd integer such that Q**2 divides q.
Here 0<|Delta|<s, so Q=1 excludes all nonzero-drift rational tails.

There is an elementary finite bound. For k=ceil(log2(s)), the m different
orbit points have distinct length-k binary prefixes since they are separated
by at least 1/s. If S(w) counts zeros minus ones, the sum of S(prefix_k)
along the orbit is k*Delta. The sum of S(w)**2 over all length-k words is
k*2**k, because the cross terms cancel. Cauchy-Schwarz gives
k*Delta**2<=m*2**k<2*s*s. Thus k<2*Q**2 for nonzero Delta.

The smaller bound used in the program is obtained by a character sum. On
G=(Z/sZ)^*, let H=<2>, and f(r)=+1 below s/2 and -1 above. Delta is the sum
of f on a coset of H. Character orthogonality expresses it as an average of
sums of f times a character chi trivial on H, with unit-modulus coefficients.
Even characters contribute zero by pairing r and s-r. If -1 belongs to H,
Delta vanishes. Otherwise exactly half the characters are odd because -1 is a
nontrivial element of order two in G/H. The sum for each odd character equals
twice its partial sum through (s-1)/2. The factors two and one-half cancel.

A primitive nonprincipal character of conductor f has complete Fourier
coefficients of absolute value sqrt(f) at units and zero at nonunits (the
Gauss sum identity). Fourier inversion of an interval bounds its partial
sum by sqrt(f)/f times sum_{h=1}^{f-1} 1/|sin(pi*h/f)|, which is at most
sqrt(f)*(1+ln(f)). This follows by pairing h,f-h and using
sin(pi*h/f)>=2*h/f for h<=f/2. For an induced character modulo odd s,
inclusion-exclusion removes the primes in P=prod_{l|s,l not dividing f} l.
Each inner sum remains a primitive partial sum, and there are at most
2**omega(P) <= (2/sqrt(3))*sqrt(s/f) terms: 2<=sqrt(l) for every l>=5.
Thus |Delta|<=(2/sqrt(3))*sqrt(s)*(1+ln(s)). Together with s|Q*Delta and
1+ln(s)<=2*s**(1/4) this gives s<=(3*Q)**4. Iterating with ln(2)<7/10
gives the integer bound in denominator_bound(). A reference for the primitive
Fourier and Gauss sum identities is J. Bell, The Polya-Vinogradov inequality,
https://jordanbell.info/LaTeX/mathematics/polya-vinogradov/polya-vinogradov.pdf .

To certify uniqueness, a state (d,v) means F_d(t)=v/q. One period w sends
it to (d+Delta,v') with v'=B*v-q*(H+d*k). The identity above implies that
0.(w) is a solution exactly when (B-1)*(v'-v)=q*Delta*k. If every phase has
sign(Delta)*d_j>=ceil(log2(q)), its next digit is unique for the non-dyadic
level. For d>=1 the overlap requires 0<2*v-q*(d+1)<=2*q/(3*2**(d+1));
the strict lower endpoint uses the non-dyadic ordinate. Reflection gives the
negative-d case. Every further period adds Delta to every phase, so uniqueness
persists. The recognizer uses a conservative rotation-invariant entry margin;
its check_ray() separately verifies the exact phase test. Every eventually
periodic non-balanced escaping path enters one of these recognized states.
Enumerating candidate denominators gives no stopping bound for transient
prefixes or for an escaping path with nonperiodic digits.
"""
import argparse
import json
from collections import Counter, defaultdict
from dataclasses import dataclass
from fractions import Fraction
from functools import lru_cache
from math import gcd, isqrt
from pathlib import Path

from rational_level_graph import children, components


def odd_square_root(q):
    """Largest odd Q with Q**2 dividing q."""
    while q % 2 == 0:
        q //= 2
    scale = 1
    prime = 3
    while prime * prime <= q:
        while q % (prime * prime) == 0:
            q //= prime * prime
            scale *= prime
        if q % prime == 0:
            q //= prime
        prime += 2
    return scale


def denominator_bound(scale):
    """From sqrt(s) <= 2 Q (1+ln s)/sqrt(3), exclusively integer bounds."""
    upper = (3 * scale) ** 4
    while True:
        bits = (upper - 1).bit_length()
        better = 4 * scale * scale * (10 + 7 * bits) ** 2 // 300
        if better >= upper:
            return upper
        upper = better


def sieve(limit):
    smallest = list(range(limit + 1))
    for p in range(2, isqrt(limit) + 1):
        if smallest[p] == p:
            for i in range(p * p, limit + 1, p):
                if smallest[i] == i:
                    smallest[i] = p
    return smallest


def prime_divisors(n, smallest):
    while n > 1:
        p = smallest[n]
        yield p
        while n % p == 0:
            n //= p


@lru_cache(maxsize=None)
def orbit_representatives(scale):
    """All doubling cosets up to reflection with nonzero Delta and s | Q*Delta."""
    if scale == 1:
        return ()
    limit = denominator_bound(scale)
    smallest = sieve(limit)
    kept = []
    for s in range(3, limit + 1, 2):
        needed = s // gcd(s, scale)
        if needed == s:
            continue
        phi = s
        for prime in prime_divisors(s, smallest):
            phi = phi // prime * (prime - 1)
        period = phi
        for prime in prime_divisors(phi, smallest):
            while period % prime == 0 and pow(2, period // prime, s) == 1:
                period //= prime
        # A nonconstant binary period has |Delta|<period and Delta == period mod 2.
        if period <= needed or (period % 2 == 0 and period <= 2 * needed):
            continue
        if period % 2 == 0 and pow(2, period // 2, s) == s - 1:
            continue
        seen = bytearray(s)
        for a in range(1, s):
            if seen[a] or gcd(a, s) != 1:
                continue
            residue, delta = a, 0
            while not seen[residue]:
                seen[residue] = seen[s - residue] = 1
                delta += 1 if 2 * residue < s else -1
                residue = 2 * residue % s
            if delta and delta % needed == 0:
                kept.append((s, a, period, delta))
    return tuple(kept)


@dataclass(frozen=True)
class Ray:
    coordinate: Fraction
    height: Fraction
    word: str
    delta: int
    margin: int


@lru_cache(maxsize=None)
def ray_candidates(q):
    odd_part = q // (q & -q)
    result = []
    for s, a, period, _ in orbit_representatives(odd_square_root(q)):
        for first in (a, s - a):
            residues = []
            residue = first
            tower = 0
            for _ in range(period):
                residues.append(residue)
                tower = 2 * tower + min(residue, s - residue)
                residue = 2 * residue % s
            assert residue == first
            height = Fraction(2 * tower, s * (2 ** period - 1))
            # A dyadic prefix changes the height by an integer followed by a
            # power of two. Thus the odd part of the reduced original q must
            # be exactly the denominator of F_d(t), for some d modulo s.
            # Doubling shifts d by one and complements negate d (up to an
            # integer in the height), so it suffices to test one phase.
            t = Fraction(first, s)
            if not any((height + d * t).denominator == odd_part for d in range(s)):
                continue
            word = ''.join(str(2 * n // s) for n in residues)
            delta = period - 2 * word.count('1')
            margin = max(word.count('1'), word.count('0'))
            for i, n in enumerate(residues):
                t = Fraction(n, s)
                # There exists an integer d with q(T(t)+dt) integral precisely
                # when the order of q*T(t) divides the order of q*t in Q/Z.
                if (q * t).denominator % (q * height).denominator == 0:
                    result.append(Ray(t, height, word[i:] + word[:i], delta, margin))
                height = 2 * height - 2 * Fraction(min(n, s - n), s)
    return tuple(result)


def check_ray(state, q, word):
    """Return an exact certificate if this state has the unique tail 0.(word)."""
    if not word or any(bit not in '01' for bit in word):
        return None
    d, v = state
    if q <= 0:
        return None
    denominator = q // gcd(q, v)
    if denominator & (denominator - 1) == 0:
        return None
    slope, value = state
    phases = []
    for bit in word:
        phases.append(slope)
        if bit == '0':
            slope, value = slope + 1, 2 * value
        else:
            slope, value = slope - 1, 2 * value - q * (slope + 1)
    delta = slope - d
    if not delta:
        return None
    guard = (q - 1).bit_length()
    sign = 1 if delta > 0 else -1
    if min(sign * phase for phase in phases) < guard:
        return None
    base = 2 ** len(word)
    k = int(word, 2)
    if (base - 1) * (value - v) != q * delta * k:
        return None
    return {"state": list(state), "word": word, "tail": str(Fraction(k, base - 1)),
            "next": [slope, value], "delta": delta, "minimum_signed_slope": min(sign * phase for phase in phases)}


def discover(p, q, band=2048, budget=100000):
    return discover_roots([p], q, band, budget)


def discover_roots(ps, q, band, budget):
    """Build one directed graph shared by the listed reduced numerators."""
    if q < 3 or q & (q - 1) == 0 or any(gcd(p, q) != 1 or not 0 < 3 * p <= 2 * q for p in ps):
        raise ValueError("Require reduced non-dyadic p/q in (0, 2/3].")
    if not ps or band < 0 or budget < len(ps):
        raise ValueError("Require roots, a nonnegative band and sufficient room for the roots.")
    guard = (q - 1).bit_length()
    # Precompute integer line equations den*v=intercept+slope*d for each t.
    lines = []
    for ray in ray_candidates(q):
        den = ray.coordinate.denominator * ray.height.denominator
        intercept = q * ray.height.numerator * ray.coordinate.denominator
        slope = q * ray.coordinate.numerator * ray.height.denominator
        lines.append((ray, den, intercept, slope))
    nodes = [(0, p) for p in ps]
    ids = {node: i for i, node in enumerate(nodes)}
    if len(ids) != len(nodes):
        raise ValueError("Repeated numerator.")
    edges, terminals, frontier = [], {}, set()
    for i, state in enumerate(nodes):
        d, v = state
        row = []
        for ray, den, intercept, slope in lines:
            # The margin makes the stopping convention invariant under rotation
            # and lets every phase pass the independent certificate check below.
            if d * ray.delta > 0 and abs(d) >= guard + ray.margin and den * v == intercept + slope * d:
                cert = check_ray(state, q, ray.word)
                assert cert is not None
                terminals[i] = cert
                break
        if i not in terminals:
            for bit, t in children(state, q):
                j = ids.get(t)
                if j is None:
                    if abs(t[0]) > band or len(nodes) >= budget:
                        frontier.add(t)
                        row.append((bit, -1))
                        continue
                    j = len(nodes)
                    nodes.append(t)
                    ids[t] = j
                row.append((bit, j))
            assert row
        edges.append(row)
    return nodes, edges, terminals, frontier


def return_words(nodes, edges, ids, group, internal_counts):
    splits = [i for i, count in zip(group, internal_counts) if count == 2]
    if len(splits) > 1:
        return None
    def state_order(i):
        d, v = nodes[i]
        return abs(d), d, v
    start = splits[0] if splits else min(group, key=state_order)
    def internal(i):
        return [(bit, j) for bit, j in edges[i] if j >= 0 and ids[j] == ids[start]]
    words = []
    for bit, j in internal(start):
        digits = [str(bit)]
        while j != start:
            ((bit, j),) = internal(j)
            digits.append(str(bit))
        words.append(''.join(digits))
    return {"state": nodes[start], "words": words}


def classify(p, q, band, budget, details=False):
    nodes, edges, terminals, frontier = discover(p, q, band, budget)
    ids, groups = components(edges)
    cycles, simple, branching, loop_with_exit = [], set(), False, False
    for number, group in enumerate(groups):
        inside = [sum(j >= 0 and ids[j] == number for _, j in edges[i]) for i in group]
        if not any(inside):
            continue
        exits = sum(len(edges[i]) for i in group) - sum(inside)
        branching |= max(inside) > 1
        loop_with_exit |= exits > 0
        simple.add(number)
        if details:
            slopes = [nodes[i][0] for i in group]
            cycles.append({"states": len(group), "slope_range": [min(slopes), max(slopes)],
                           "split_states": inside.count(2), "exits": exits,
                           "first_returns": return_words(nodes, edges, ids, group, inside)})
    points = None
    if branching:
        kind = "continuum"
    elif frontier:
        kind = "unresolved"
    elif loop_with_exit:
        kind = "countably_infinite"
    else:
        kind = "finite"
        counts = [0] * len(groups)
        for number in reversed(range(len(groups))):
            if number in simple:
                counts[number] = 1
            else:
                (i,) = groups[number]
                counts[number] = 1 if i in terminals else sum(counts[ids[j]] for _, j in edges[i])
        points = counts[ids[0]]
    out = {"p": p, "q": q, "kind": kind, "points": points, "states": len(nodes),
           "edges": sum(map(len, edges)), "branch_states": sum(len(row) == 2 for row in edges),
           "max_abs_slope": max(abs(d) for d, _ in nodes), "frontier": len(frontier),
           "rays": list(terminals.values())}
    if details:
        out["cycles"] = cycles
        out["frontier_sample"] = sorted(frontier)[:10]
    return out


def denominator_report(q, numerators, band, budget):
    results = []
    classes = defaultdict(list)
    stops = defaultdict(list)
    for p in numerators:
        row = classify(p, q, band, budget)
        key = str(row["points"]) if row["kind"] == "finite" else row["kind"]
        classes[key].append(p)
        for ray in row['rays']:
            stops[tuple(ray['state']) + (ray['word'], ray['tail'])].append(p)
        results.append([p, row["kind"], row["points"], row["states"], row["frontier"]])
    return {"q": q, "classes": dict(classes), "terminal_states":
            [{"state": [d, v], "word": w, "tail": t, "numerators": ps}
             for (d, v, w, t), ps in sorted(stops.items())], "rows": results}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    target = parser.add_mutually_exclusive_group(required=True)
    target.add_argument("--height", type=Fraction)
    target.add_argument("--q", type=int)
    target.add_argument("--candidate-q", type=int)
    target.add_argument("--survey", type=Path, nargs='+')
    parser.add_argument("--max-q", type=int, default=314)
    parser.add_argument("--band", type=int, default=2048)
    parser.add_argument("--budget", type=int, default=100000)
    args = parser.parse_args()
    if args.candidate_q is not None:
        if args.candidate_q < 1:
            parser.error("q must be positive")
        q = args.candidate_q
        scale = odd_square_root(q)
        result = {"q": q, "square_root": scale,
                  "denominator_bound": 0 if scale == 1 else denominator_bound(scale),
                  "candidates": [{"tail": str(r.coordinate), "height": str(r.height),
                                  "word": r.word, "delta": r.delta} for r in ray_candidates(q)]}
    elif args.height is not None:
        result = classify(args.height.numerator, args.height.denominator, args.band, args.budget, True)
    elif args.q is not None:
        q = args.q
        if q < 3 or q & (q - 1) == 0:
            parser.error("q must have an odd factor greater than one")
        result = denominator_report(q, (p for p in range(1, 2 * q // 3 + 1) if gcd(p, q) == 1),
                                    args.band, args.budget)
    else:
        totals = Counter()
        seen = set()
        for path in args.survey:
            with path.open(encoding="utf-8") as records:
                for line in records:
                    old = json.loads(line)
                    q = old["q"]
                    if q > args.max_q:
                        continue
                    if q in seen:
                        parser.error("Overlapping survey denominators: " + str(q))
                    seen.add(q)
                    ps = [p for p, _, _, _, frontier in old["rows"] if frontier]
                    if not ps:
                        continue
                    row = denominator_report(q, ps, args.band, args.budget)
                    totals.update((kind, bool(frontier)) for _, kind, _, _, frontier in row['rows'])
                    print(json.dumps(row, separators=(',', ':')), flush=True)
        result = {"max_q": args.max_q, "denominators_read": len(seen), "tallies":
                  [{"kind": k, "retains_frontier": f, "rows": n} for (k, f), n in sorted(totals.items())]}
    print(json.dumps(result, ensure_ascii=False, indent=None if args.survey else 2))


if __name__ == "__main__":
    main()