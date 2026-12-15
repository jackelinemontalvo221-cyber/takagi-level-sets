"""Reproducible integer certificates for the two spectra at t=1/4.

Run with Python 3.10+ and NumPy. Floating point iterations propose integer
vectors and select edges. Every inequality in the proof is checked on
integers. No external data or files are needed. Do not run with -O.
"""
from collections import Counter
from functools import lru_cache
from math import gcd, log2
from fractions import Fraction
import numpy as np

if not __debug__:
    raise RuntimeError("enable Python assertions")

D, L = 34, 20
UNIT = 10**28
STEP = 10**11


@lru_cache(None)
def step(bag, z, local):
    new = Counter()
    for d, k, w in bag:
        for b in range(2 if d else 1):
            e, j = d + 1 - 2*b, 2*k + z - (d+1)*b
            if 0 <= j <= e:
                value = w * (2 if e == 0 else 1)
                if local:
                    new[e, j] = max(new[e, j], value)
                else:
                    new[e, j] += value
    return tuple((d, k, w) for (d, k), w in sorted(new.items()))


def reduce_bag(t):
    factor = gcd(*(w for d, k, w in t))
    return factor, tuple((d, k, w//factor) for d, k, w in t)


def idx(d, k):
    return d*(d+1)//2 + k


def graph(local, D, L):
    # Include all one-state vectors below D. Then breadth-first from the root.
    bags = [((d, k, 1),) for d in range(D) for k in range(d+1)]
    index = {v: i for i, v in enumerate(bags)}
    layer = {bags[0]}
    seen = layer.copy()
    for _ in range(L):
        layer = {reduce_bag(c)[1] for u in layer for z in (0, 1)
                 if (c := step(u, z, local))} - seen
        for b in sorted(layer):
            if b not in index:
                index[b] = len(bags)
                bags.append(b)
        seen.update(layer)
    N = len(bags)
    rows = []
    for i, u in enumerate(bags):
        for z in (0, 1):
            pending = step(u, z, local)
            while pending:
                # Partition into longest available consecutive subvectors.
                for end in range(len(pending), 0, -1):
                    f, h = reduce_bag(pending[:end])
                    j = index.get(h)
                    if j is None and end == 1:
                        d, k, _ = h[0]
                        assert d == D
                        j = N + int(k == D)
                    if j is not None:
                        rows.append((2*i+z, j, f))
                        pending = pending[end:]
                        break
                else:
                    raise AssertionError("incomplete partition")
    return bags, rows


def root_floor(x, r):
    """Exact floor of the positive r-th root by Newton iteration."""
    if x == 0:
        return 0
    v = 1 << ((x.bit_length()+r-1)//r)
    while True:
        u = ((r-1)*v + x//(v**(r-1)))//r
        if u >= v:
            assert v**r <= x < (v+1)**r
            return v
        v = u


def qpower(x):
    return root_floor(x**25, 16)


def upper(local, bags, rows):
    # At and above D the diagonal d=k has cost 4(2/3)^d.
    # Other states have cost 1/100. Work in common integer units.
    q = 25/16
    n = len(bags)
    i, j, w = np.array(rows).T
    v = np.ones(n+2)
    v[n:] = [0.01, 4*(2/3)**D]
    for _ in range(670):
        if local:
            new = np.bincount(i//2, weights=(v[j]*w)**q, minlength=n)**(1/q)
        else:
            t = np.bincount(i, weights=v[j]*w, minlength=2*n)
            new = (t[::2]**q + t[1::2]**q)**(1/q)
        v[:n] = (v[:n]+new/new[0])/2
    scale = UNIT*3**D
    base, top = scale//100, 4*UNIT*2**D
    costs = [int(round(x*scale)) for x in v[:n]] + [base, top]
    assert min(costs) > 0 and L+1 < D
    assert max(costs[idx(D-1, 0):idx(D-1, D-1)]) <= base
    assert costs[idx(D-1, D-1)]*2 <= 3*top

    # Upper numerators use ceil enclosures. Denominators use floor.
    # For max, bound the q-th power by a sum. For total, use Minkowski.
    if local:
        result = [0]*n
        for bit, dst, mult in rows:
            result[bit//2] += qpower(costs[dst]*mult)+1
    else:
        parts = [0]*(2*n)
        for bit, dst, mult in rows:
            parts[bit] += costs[dst]*mult
        result = [qpower(parts[2*a])+qpower(parts[2*a+1])+2 for a in range(n)]
    upper_num = max(x*STEP//qpower(costs[k])+1 for k, x in enumerate(result))
    assert upper_num**16*2**25 >= 3**25*STEP**16
    assert (qpower(base+top)+qpower(base)+2)*STEP <= upper_num*qpower(base)
    # log2(lambda) - 25/64 < target / 10000
    target = 6849 if local else 6966
    assert upper_num**40000 < STEP**40000 * 2**(4*target+15625)
    print("upper: lambda <=", upper_num, "/", STEP, "implies <", target, "/10000")


def lower_matrix(local, bags, rows):
    n = len(bags)
    i, j, w = np.array([(i, j, w) for i, j, w in rows if j < n]).T
    if local:
        # Choose a single existing subvector per state and vertical bit.
        # This one fixed choice is used at all three (and all other) q.
        x = np.ones(n)
        for _ in range(280):
            s = np.zeros(2*n)
            vals = x[j] * w**log2(3)
            np.maximum.at(s, i, vals)
            y = s[::2]+s[1::2]
            x = (x+y/y[0])/2
        candidates = np.flatnonzero(vals == s[i])
        pick = candidates[np.unique(i[candidates], return_index=True)[1]]
        assert len(set(map(int, i[pick]))) == len(pick)
        i, j, w = i[pick], j[pick], w[pick]
    # Discard states without a path to a vector having positive terminal mass.
    valid = np.array([bag[0][:2] == (0, 0) for bag in bags])
    steps = 0
    while True:
        more = valid.copy()
        more[i[valid[j]]//2] = True
        if np.array_equal(more, valid):
            break
        valid = more
        steps += 1
    assert valid[0] and steps <= 40
    keep = valid[i//2] & valid[j]
    renumber = np.cumsum(valid)-1
    print("lower: states", int(valid.sum()), "edges", int(keep.sum()),
          "maximum completion length", steps)
    return renumber[i[keep]//2], renumber[j[keep]], w[keep], int(valid.sum())


def enclose_matrix(i, j, w, n, p):
    # q = p/200. Only the rounded entries of the trial vector are used.
    vec = np.ones(n)
    weights = w**(p/200)
    for _ in range(1450):
        a = np.bincount(i, weights=weights*vec[j], minlength=n)
        vec = (vec+a/a[0])/2
    h = [int(round(x*UNIT)) for x in vec]
    assert min(h) > 0
    coeff = {int(a): root_floor(int(a)**p * UNIT**200, 200) for a in np.unique(w)}
    lo, hi = [0]*n, [0]*n
    for u, v, k in zip(i.tolist(), j.tolist(), w.tolist()):
        lo[u] += coeff[k]*h[v]
        hi[u] += (coeff[k]+1)*h[v]
    left = min(STEP*x//(UNIT*y) for x, y in zip(lo, h))
    right = max(STEP*x//(UNIT*y)+1 for x, y in zip(hi, h))
    print("  q =", p, "/200, lambda in", (left, right), "/", STEP)
    # Each is a bound for 2^(800 * [log2(lambda) - q/4]).
    return (Fraction(left, STEP)**800/2**p, Fraction(right, STEP)**800/2**p)


def prove(local):
    print("\n" + ("Local F" if local else "Whole f"))
    bags, rows = graph(local, D, L)
    print("vectors", len(bags), "terms", len(rows))
    upper(local, bags, rows)
    mat = lower_matrix(local, bags, rows)
    p = 311 if local else 313
    a, b, c = [enclose_matrix(*mat, r) for r in (p-1, p, p+1)]
    assert min(a[0], c[0]) > b[1]
    # Supporting secants of the convex log-growth function.
    fixed = b[0]**2/max(a[1], c[1])
    target = 6845 if local else 6937
    assert fixed**25 > 2**(2*target)
    print("lower secant bound >", target, "/10000")


if __name__ == "__main__":
    prove(True)
    prove(False)
