"""Verify the smallest odd denominator part of a non-dyadic rational Takagi
height with a countably infinite level set. Run with Python 3.10 or later.

For odd q < 315 the scan is exhaustive over recurrent positive-slope forks,
independently of how many powers of 2 divided the original denominator.
It reconstructs explicit balanced return words for the five possible cycles'
exits. The attainment at q = 315 is checked separately, by the closed binary
graph for 22/315 (finite size is verified before its cardinality is used).
No numerical tolerances or survey-data files are used.
"""

from collections import Counter, deque
from math import gcd

from rational_level_graph import analyze


def fork_states(q):
    # e = 2v - q(d+1) is positive and e <= q/(3*2^d) at a fork.
    # A strictly positive infinite tail has v/q <= d, which rules out
    # forks with d=1.  Negative excursions are obtained by reflection.
    for d in range(2, q.bit_length()):
        first = 1 if d % 2 == 0 else 2
        for e in range(first, q // (3 << d) + 1, 2):
            v = (q * (d + 1) + e) // 2
            if gcd(q, v) == 1:
                yield d, v


def positive_step(q, state):
    d, v = state
    e = 2 * v - q * (d + 1)
    if e == 0 or not 0 < v < q * d:
        raise ValueError("Positive-tail hypotheses failed")
    if e > 0:
        return d - 1, e
    return d + 1, 2 * v


def verify_escaping_ray():
    # Each pair represents a+bt at the beginning of the current digit,
    # for every nonnegative integer t. A period increases t by one.
    d, v = (10, 2), (394, 60)
    for bit in "0010":
        e = (2*v[0] - 225*(d[0]+1), 2*v[1] - 225*d[1])
        if bit == "1":
            assert e[0] > 0 and e[1] >= 0
            d, v = (d[0]-1, d[1]), e
        else:
            assert e[0] < 0 and e[1] <= 0
            d, v = (d[0]+1, d[1]), (2*v[0], 2*v[1])
    assert (d, v) == ((12, 2), (454, 60))


def classify_start(q, start):
    state = start
    seen = set()
    while state not in seen:
        if q == 225 and state == (10, 394):
            return "escapes", len(seen)
        # This is an error guard, never a negative mathematical verdict.
        if len(seen) >= 6_000:
            raise RuntimeError(f"Unresolved positive tail from {q=} {start=}")
        seen.add(state)
        state = positive_step(q, state)
    outcome = "recurrent" if state == start else "transient"
    return outcome, len(seen)


def balanced_exit_word(p, q, search_band=128):
    # A positive certificate needs only one word, so restricting this search
    # to a band cannot introduce a false verdict. Every returned word is
    # checked below, without using the band or the graph implementation.
    root = (0, p)
    parent = {root: None}
    queue = deque([root])
    while queue:
        d, v = state = queue.popleft()
        for bit, nxt in (("0", (d+1, 2*v)), ("1", (d-1, 2*v-q*(d+1)))):
            h, u = nxt
            if h < 0 or h > search_band or u < 0:
                continue
            if 3 * (u-q*h) > ((2*q) >> h):
                continue
            if nxt == root:
                word = [bit]
                while state != root:
                    state, bit = parent[state]
                    word.append(bit)
                return "".join(reversed(word))
            if h > 0 and nxt not in parent:
                parent[nxt] = (state, bit)
                queue.append(nxt)
    raise RuntimeError(f"No balanced return proof found for {p}/{q}")


def verify_balanced_return(p, q, word):
    # For an integer word k of length n, the scaled height 2^n T(k/2^n)
    # is exactly the integer sum below. The equality is precisely the
    # fixed-height condition for repeating this balanced word.
    assert word and word.count("0") == word.count("1")
    n, k = len(word), int(word, 2)
    scaled_height = 0
    for j in range(1, n + 1):
        mod = 1 << j
        residue = k % mod
        scaled_height += min(residue, mod-residue)
    assert q * scaled_height == ((1 << n) - 1) * p


def main():
    verify_escaping_ray()
    counts = Counter()
    longest = (0, 0, ())
    recurrent = []
    for q in range(3, 315, 2):
        for start in fork_states(q):
            outcome, steps = classify_start(q, start)
            counts[outcome] += 1
            longest = max(longest, (steps, q, start))
            if outcome != "recurrent":
                continue
            d, v = start
            e = 2*v - q*(d+1)
            p = e << (d+1)
            assert 0 < 3*p <= 2*q
            # The alternative digit 0 and the next d+1 digits 1 lead
            # from (d,v) to (0,p).  The infinite tail can now be chosen
            # from an uncountable zero-slope level set.
            dd, vv = d+1, 2*v
            for _ in range(d+1):
                dd, vv = dd-1, 2*vv-q*(dd+1)
            assert (dd, vv) == (0, p)
            word = balanced_exit_word(p, q)
            verify_balanced_return(p, q, word)
            recurrent.append((q, start, steps, p, len(word)))
            print(f"q={q}, fork={start}, period={steps}, exit={p}/{q}, "
                  f"balanced return word ({len(word)} digits)={word}")
    assert counts == Counter(transient=1575, recurrent=5, escapes=2)
    assert [row[0] for row in recurrent] == [65, 225, 247, 251, 311]
    print("All odd q from 3 through 313:", dict(counts))
    print("Longest finite check (steps, q, starting fork):", longest)
    assert classify_start(315, (2, 478)) == ("recurrent", 24)
    result = analyze(22, 315)
    assert result["frontier"] == 0 and result["kind"] == "countably_infinite"
    print("Attained at 22/315:", result["kind"], "; graph states:", result["states"])


if __name__ == "__main__":
    main()
