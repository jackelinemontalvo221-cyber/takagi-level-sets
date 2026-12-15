"""Integer certificates for the transition of the local pressure P_B.

Run python -B critical.py with NumPy, quarter.py and counts/n01.tsv through
counts/n25.tsv in this directory. The kernel check also uses n26 if present.
The new graph bounds on q_c do not depend on the histogram files.

The variable z denotes 2**q. The multiplier on a selected normalized piece
is a power 2**r before taking the q-th power and exactly z**r afterwards.
Floating point only proposes the dictionary, choices and trial columns.
Acceptance uses reconstructed transitions and integer inequalities.
"""
import os
import sys

sys.dont_write_bytecode = True
for key in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS",
            "NUMEXPR_NUM_THREADS", "BLIS_NUM_THREADS", "VECLIB_MAXIMUM_THREADS"):
    os.environ[key] = "1"

from collections import Counter
from fractions import Fraction
from math import comb
from pathlib import Path

import numpy as np
import quarter

if not __debug__:
    raise RuntimeError("run without -O to enable certificate checks")

DEPTH, LAYERS, ROUNDS, BATCH = 260, 14, 36, 2900
CAP = 32
Z_LEFT, Z_RIGHT = Fraction(2103, 1000), Fraction(2149, 1000)
SCALE = 10**18
LAMBDA = Fraction(20000001, 10000000)


def histogram_check():
    """An independent, weaker lower bound using the first-passage kernel."""
    folder = Path(__file__).resolve().parent / "counts"
    counts = [Counter({0: 1})]
    for n in range(1, 27):
        path = folder / f"n{n:02d}.tsv"
        if n == 26 and not path.exists():
            break
        rows = path.read_text(encoding="utf-8").splitlines()
        assert rows[0].split() == ["weight", "returns", "heights"]
        c, total = Counter(), 0
        for row in rows[1:]:
            w, r, nwords = map(int, row.split())
            assert 1 <= r <= n and 2**r <= w <= 2**n and nwords > 0
            c[r] += nwords
            total += nwords * w
        assert total == comb(2*n, n)
        counts.append(c)
    for m, z, target in ((26, Fraction(202552, 100000), 101829),
                         (27, Fraction(202649, 100000), 101898)):
        if len(counts) < m:
            continue
        # tail[j] = sum_{l>=j} Catalan(l-1) / 4**l, tail[1] = 1/2.
        tail = [None, Fraction(1, 2)]
        for l in range(1, m):
            tail.append(tail[-1] - Fraction(comb(2*l-2, l-1) // l, 4**l))
        kernel = z * sum(tail[m-k] * sum(c * z**r for r, c in counts[k].items())
                         / 4**k for k in range(m))
        assert kernel < 1 and z**100000 > 2**target
        print(f"kernel m={m}, z={z}, floor(10^12 K)={int(kernel*10**12)}, "
              f"q_c > {target}/100000")


def pick_edges(n, bits, values):
    """One candidate per nonempty (source, input bit), ties by first index."""
    best = np.zeros(2*n)
    np.maximum.at(best, bits, values)
    candidates = np.flatnonzero(values == best[bits])
    return candidates[np.unique(bits[candidates], return_index=True)[1]]


def adaptive_graph():
    """Keep some successors whole instead of partitioning them.

    High estimated flow times a large loss at a split gives priority.
    These choices are only a search heuristic. Every split is checked later.
    """
    bags, _ = quarter.graph(True, DEPTH, LAYERS)
    lookup = {b: i for i, b in enumerate(bags)}
    edges, pending = [], []

    def append_rows(bag):
        for z in (0, 1):
            v = tuple(t for t in quarter.step(bag, z, True) if t[0] < DEPTH)
            if not v:
                edges.append([])
                continue
            whole = quarter.reduce_bag(v)
            parts = []
            while v:
                for k in range(len(v), 0, -1):
                    a, w = quarter.reduce_bag(v[:k])
                    if w in lookup:
                        parts.append((lookup[w], a))
                        v = v[k:]
                        break
                else:
                    raise AssertionError("no singleton")
            if len(parts) >= 2:
                pending.append((len(edges), whole))
            edges.append(parts)

    for bag in bags:
        append_rows(bag)
    p = np.ones(len(bags))
    x = p.copy()
    for cycle in range(ROUNDS):
        n = len(bags)
        i, j, w = np.array([(row, dst, mult) for row, terms in enumerate(edges)
                           for dst, mult in terms], dtype=np.int32).T
        x = np.pad(x, (0, n-len(x)), constant_values=1)
        p = np.pad(p, (0, n-len(p)))
        a = w.astype(float)**1.10
        for _ in range(45 if cycle else 190):
            vals = x[j] * a
            best = np.zeros(2*n)
            np.maximum.at(best, i, vals)
            new = best[::2] + best[1::2]
            x = (x + new/new[0]) / 2
        pick = pick_edges(n, i, vals)
        dst, wt, src = j[pick], a[pick], i[pick]//2
        for _ in range(80 if cycle else 300):
            v = np.bincount(dst, weights=wt*p[src], minlength=n)
            p = (p + v/v.sum()) / 2
        loss = (np.bincount(i, weights=vals, minlength=2*n) - best)*np.repeat(p, 2)
        priority = {}
        for row, (mult, vec) in pending:
            if vec[-1][0] < CAP and vec not in lookup:
                priority[vec] = priority.get(vec, 0) + loss[row]
        top = sorted(priority, key=priority.get, reverse=True)[:BATCH]
        for vec in top:
            lookup[vec] = len(bags)
            bags.append(vec)
        later = []
        for row, (mult, vec) in pending:
            if vec in lookup:
                edges[row] = [(lookup[vec], mult)]
            else:
                later.append((row, (mult, vec)))
        pending = later
        for idx in range(n, len(bags)):
            append_rows(bags[idx])
    quarter.step.cache_clear()
    return bags, edges


def certified_edges(bags, edges):
    """Recompute each bit successor, independent of the search heuristic."""
    assert len(edges) == 2*len(bags)
    assert len(set(bags)) == len(bags)
    assert CAP > LAYERS+1 and DEPTH > CAP+2
    singletons = quarter.idx(DEPTH, 0)
    for d in range(DEPTH):
        for k in range(d+1):
            assert bags[quarter.idx(d, k)] == ((d, k, 1),)
    out = []
    for u, bag in enumerate(bags):
        if u >= singletons:
            assert len(bag) > 1 and max(d for d, k, w in bag) < CAP
        assert list(bag) == sorted(bag)
        assert all(0 <= k <= d and w > 0 and w & (w-1) == 0
                   for d, k, w in bag)
        for bit in (0, 1):
            expected = Counter()
            for d, k, w in bag:
                a = 2*k + bit
                if a <= d+1:
                    if d+1 < DEPTH:
                        expected[d+1, a] = max(expected[d+1, a], w)
                    else:
                        assert bag == ((DEPTH-1, k, 1),)
                if d+1 <= a <= 2*d:
                    s = d-1, a-d-1
                    expected[s] = max(expected[s], w*(2 if d == 1 else 1))
            for v, mult in edges[2*u+bit]:
                assert 0 <= v < len(bags)
                assert mult > 0 and mult & (mult-1) == 0
                for e, j, a in bags[v]:
                    # pop also checks that the supports are disjoint.
                    assert expected.pop((e, j)) == mult*a
                out.append((2*u+bit, v, mult.bit_length()-1))
            assert not expected
    print("verified dictionary", len(bags), "vectors,", len(out), "pieces")
    return np.asarray(out, dtype=np.int64).T


def solve(mv, rhs, tolerance, steps):
    """BiCGSTAB is used only to suggest a vector. No error bound is assumed."""
    x = np.zeros_like(rhs)
    for restart in range(3):
        r = rhs - mv(x)
        shadow = r.copy()
        direction = r.copy()
        rho = np.dot(r, shadow)
        for k in range(steps):
            image = mv(direction)
            den = np.dot(image, shadow)
            if den == 0 or rho == 0:
                break
            a = rho / den
            s = r - a*image
            t = mv(s)
            tt = np.dot(t, t)
            if tt == 0:
                x = x + a*direction
                break
            omega = np.dot(s, t) / tt
            x = x + a*direction + omega*s
            r = s - omega*t
            if (k+1) % 25 == 0 and np.max(np.abs(r)) < tolerance:
                break
            if omega == 0:
                break
            previous, rho = rho, np.dot(r, shadow)
            direction = r + (rho/previous)*(a/omega)*(direction-omega*image)
        if np.max(np.abs(rhs - mv(x))) < tolerance:
            return x
    return x


def factors(z, powers):
    """Common-denominator integer numerators for every z**r."""
    a, b = z.numerator, z.denominator
    rmax = int(max(powers))
    return [a**k * b**(rmax-k) for k in range(rmax+1)], b**rmax


def certify_flat(bags, bits, dst, powers):
    """The full partition graph is dominated by a linear transfer matrix.

    Give every singleton with slope d >= H left weight 1. Normalize finite
    left weights h by SCALE. For any target (d,k) with d>=H, each incoming
    singleton fixes its bit by parity. The predecessors have slopes d-1,
    d+1 and integer coordinates k//2, (k+d+2)//2 respectively. Both
    multipliers are one. A nonsingleton has slopes below CAP and cannot
    contribute there. At d=H-1 only the incoming edge from H is exterior.

    Hence the checked finite column inequalities imply h^T A <= 2 h^T on
    the entire infinite graph. The q-moment W at each step is bounded by
    the linear transfer of the preceding W. The time-zero weighted sum
    is finite because only finitely many vectors have a root coordinate.
    Thus W_root(p) = O(2**p) and P_B(q)=1.
    """
    z = Z_LEFT
    n = len(bags)
    H = CAP+1
    first, stop, singles = (quarter.idx(d, 0) for d in (H-1, H, DEPTH))
    inside = np.ones(n, dtype=bool)
    inside[stop:singles] = False
    keep = inside[bits//2] & inside[dst]
    src, to, ex = bits[keep]//2, dst[keep], powers[keep]
    c = float(z)**ex
    rhs = inside.astype(float)*1e-8
    rhs[first:stop] += 1
    def mv(v):
        return 2*v - np.bincount(to, weights=c*v[src], minlength=n)
    vec = solve(mv, rhs, 1e-10, 1000)
    h = [int(round(float(a)*SCALE)) for a in vec]
    assert min(h) >= 0 and h[0] > 0
    assert max(h[first:stop]) <= SCALE
    nums, den = factors(z, ex)
    lhs = [0]*n
    for u, v, r in zip(src.tolist(), to.tolist(), ex.tolist()):
        lhs[v] += nums[r]*h[u]
    for v in range(first, stop):
        lhs[v] += SCALE*den
    assert all(x <= 2*y*den for x, y in zip(lhs, h))
    print(f"flat: z={z}, H={H}, {int(inside.sum())} finite columns, "
          f"interface <= {max(h[first:stop])}/{SCALE}, positive root")


def completion(bags, bits, dst):
    """Reverse reachability, allowing the empty word at a terminal vector."""
    live = np.array([v[0][:2] == (0, 0) for v in bags])
    depth = 0
    while True:
        more = live.copy()
        more[bits[live[dst]]//2] = True
        if np.array_equal(more, live):
            return live, depth
        live = more
        depth += 1


def certify_active(bags, bits, dst, powers):
    """Choose a single subvector at each bit and discard high slopes.

    Every retained transition lower-bounds the exact local transfer.
    For the selected graph, A h >= lambda h and h(root)>0 imply
    W_root(p+j) summed over finitely many completion lengths j is at
    least a positive constant times lambda**p. Hence P_B(q)>1.
    """
    z = Z_RIGHT
    n = len(bags)
    live, _ = completion(bags, bits, dst)
    allowed = live[dst]
    i, j, r = bits[allowed], dst[allowed], powers[allowed]
    x = live.astype(float)
    weights = float(z)**r
    for _ in range(400):
        vals = x[j]*weights
        best = np.zeros(2*n)
        np.maximum.at(best, i, vals)
        nxt = best[::2] + best[1::2]
        x = (x + nxt/nxt[0]) / 2
    pick = pick_edges(n, i, vals)
    i, j, r = i[pick], j[pick], r[pick]
    assert len(set(map(int, i))) == len(i)
    live, depth = completion(bags, i, j)
    assert live[0]
    keep = live[j]
    i, j, r = i[keep], j[keep], r[keep]
    to = np.zeros((2, n), dtype=np.int32)
    val = np.zeros((2, n))
    to[i % 2, i//2] = j
    val[i % 2, i//2] = float(z)**r

    # Solve an intentionally inhomogeneous equation. Its slack helps
    # rounding. Clipping negative coordinates can only help positive rows.
    def mv(v):
        av = val[0]*v[to[0]] + val[1]*v[to[1]]
        return float(LAMBDA)*v - av
    candidate = solve(mv, -live.astype(float), 0.12, 2400)
    h = [max(0, int(round(float(a)*SCALE))) if ok else 0
         for a, ok in zip(candidate, live)]
    assert h[0] > 0
    assert all(not h[k] or live[k] for k in range(n))
    nums, den = factors(z, r)
    lhs = [0]*n
    for row, v, power in zip(i.tolist(), j.tolist(), r.tolist()):
        lhs[row//2] += nums[power]*h[v]
    assert LAMBDA > 2 and all(
        LAMBDA.denominator*x >= LAMBDA.numerator*den*y
        for x, y in zip(lhs, h)
    )
    print(f"active: z={z}, lambda >= {LAMBDA}, {int(live.sum())} live vertices, "
          f"{len(i)} edges, {sum(v > 0 for v in h)} positive entries, "
          f"maximum completion length {depth}")


def prove():
    histogram_check()
    bags, edges = adaptive_graph()
    data = certified_edges(bags, edges)
    del edges
    certify_flat(bags, *data)
    certify_active(bags, *data)
    assert Z_LEFT**10000 > 2**10724 and Z_RIGHT**10000 < 2**11037
    print("1.0724 < log2(2103/1000) <= q_c < log2(2149/1000) < 1.1037")


if __name__ == "__main__":
    prove()
