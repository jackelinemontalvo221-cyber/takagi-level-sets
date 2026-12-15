"""Read counts/n01.tsv through n26.tsv where present and audit each table.

Run with Python 3.10 or later, without third-party packages. Nothing is
written. Each histogram row (w, r, f) describes f distinct vertical words
of 2*n bits with w signed balanced horizontal words and maximum return
count r among the corresponding nonnegative words.

Four checks use different representations of the same finite problem.

* Integer tent sums on all nonnegative walks, to n=12 inclusive.
* Coinciding endpoint intervals for ordered pairs and triples of signed
  horizontal words. This gives the second and third moments at every n.
* A prefix/suffix join with multiplicities capped at two, giving the
  number of distinct heights and the number with w == 2**r.
* A two-bit upper bound at odd slopes certifying a unique maximum.

The moment and support checks do not determine the full joint histogram
at the larger levels. All arithmetic is exact.
"""

from collections import Counter, defaultdict
from functools import cache
from itertools import product
from math import comb
from pathlib import Path


DIRECT_LIMIT = 12
LIMIT = 26
TABLES = Path(__file__).resolve().parent / "counts"
# Encodes (slope, carry) by slope * RADIX + carry. Allow one extra
# upward step before pruning slopes greater than LIMIT.
RADIX = LIMIT + 2


def check(condition, message):
    if not condition:
        raise ValueError(message)


def read_histogram(path, n):
    lines = path.read_text(encoding="utf-8-sig").splitlines()
    check(lines and lines[0] == "weight\treturns\theights",
          f"{path.name}: unexpected or missing header")
    result = {}
    for line_number, line in enumerate(lines[1:], 2):
        where = f"{path.name} line {line_number}"
        fields = line.split("\t")
        check(len(fields) == 3, f"{where}: expected 3 fields")
        w, r, f = map(int, fields)
        check(1 <= r <= n and (1 << r) <= w <= (1 << n)
              and w % 2 == 0 and f > 0, f"{where}: invalid entry")
        check((w, r) not in result, f"{where}: duplicate histogram key")
        result[w, r] = f
    check(result, f"{path.name}: empty histogram")
    return result


def tent_histogram(n):
    """Evaluate 2**(2*n) T(x/2**(2*n)) directly at Dyck addresses x.

    The term at scale j is the distance from x to a multiple of 2**j.
    Independent sign choices on r complete excursions give 2**r signed
    words with this absolute walk.
    """
    masks = [(1 << j) - 1 for j in range(1, 2*n + 1)]
    heights = {}
    pending = [(0, 0, 0, 0)]  # length, address, slope, returns
    paths = 0
    while pending:
        length, x, d, r = pending.pop()
        if length == 2*n:
            code = sum(min(x & mask, (-x) & mask) for mask in masks)
            w, peak = heights.get(code, (0, 0))
            heights[code] = (w + (1 << r), max(peak, r))
            paths += 1
            continue
        if d < 2*n - length:
            pending.append((length + 1, 2*x, d + 1, r))
        if d > 0:
            pending.append((length + 1, 2*x + 1, d - 1, r + (d == 1)))
    check(paths == comb(2*n, n) // (n+1), f"n={n}: incorrect Dyck path count")
    return Counter(heights.values())


@cache
def children(a, b, left):
    """Two new endpoint intervals of an old interval with ends -a and b.

    An old pair (L,R) becomes (2L,L+R+1) and (L+R+1,2R). Reversing
    orientation simply swaps the children and reverses both intervals.
    Do not collapse identical children, since the two bits are distinct.
    """
    mid = b - a + 1
    return tuple((min(i, j), max(i, j))
                 for i, j in ((-2*a, mid), (mid, 2*b))
                 if abs(i - j) <= left)


def signed_moments(last, order):
    """Count ordered tuples of signed words of equal final height.

    Endpoints at depth l are scaled by 2**l. Their difference is the
    signed slope. A word can be balanced with t bits left only if the
    absolute slope is at most t. Descendant heights lie in
    [min(L,R), max(L,R)+2/3] at the present scale, by the bound on T.
    Thus integer endpoints require a common intersection already among
    the unextended intervals [min(L,R), max(L,R)].

    Translate each tuple so the largest lower endpoint is zero. Sort
    the intervals to pool equivalent states, retaining the total number
    of ordered tuples. At each even depth the all-zero key counts
    exactly the tuples of balanced words sharing one ordinate. Pruning
    with the largest final depth keeps all shorter balanced solutions.
    """
    origin = ((0, 0),) * order
    states = {origin: 1}
    answers = {}
    for length in range(1, 2*last + 1):
        left = 2*last - length
        next_states = defaultdict(int)
        for key, frequency in states.items():
            choices = [children(a, b, left) for a, b in key]
            for intervals in product(*choices):
                h = max(lo for lo, _ in intervals)
                if any(hi < h for _, hi in intervals):
                    continue
                dest = tuple(sorted((h-lo, hi-h) for lo, hi in intervals))
                next_states[dest] += frequency
        states = next_states
        if length % 2 == 0:
            answers[length//2] = states.get(origin, 0)
    return answers


# Separate support test. At a cut let d be the nonnegative slope and
# k the integer carry from the unprocessed low bits of the height. If
# a horizontal bit x and a vertical bit z are appended then
#     d' = d + 1 - 2*x,    k' = 2*k + z - (d+1)*x.
# Both ends of a complete path have (d,k)=(0,0). For a balanced
# continuation the scaled remaining endpoint value is k plus a binary
# fraction in [0,1). This value lies in [0,d+2/3], hence 0 <= k <= d.


@cache
def forward(state):
    """All (height bit, successor) options for a nonnegative walk."""
    d, k = divmod(state, RADIX)
    choices = []
    for z in (0, 1):
        h = 2*k + z
        if h <= d + 1:  # x = 0
            choices.append((z, (d+1)*RADIX + h))
        if d+1 <= h <= 2*d:  # x = 1
            choices.append((z, (d-1)*RADIX + h-d-1))
    return tuple(choices)


@cache
def backward(state):
    """Read from the low end. The old slope and carry fix z by parity."""
    d, k = divmod(state, RADIX)
    options = []
    if d > 0:  # x = 0
        options.append((k % 2, (d-1)*RADIX + k//2))
    h = k + d + 2  # x = 1
    options.append((h % 2, (d+1)*RADIX + h//2))
    return tuple(options)


def advance(classes, transition, last):
    """Group equal lists of possible cut states, counted up to two.

    A list contains 2*state + flag, with flag 0 for one path and 1
    for at least two. Its dictionary value counts vertical strings.
    """
    result = defaultdict(int)
    for group, frequency in classes.items():
        options = ({}, {})
        for item in group:
            state, many = divmod(item, 2)
            for bit, dest in transition(state):
                if dest >= (last+1)*RADIX:
                    continue
                bucket = options[bit]
                bucket[dest] = many or int(dest in bucket)
        for bucket in options:
            if bucket:
                key = tuple(sorted(2*q + flag for q, flag in bucket.items()))
                result[key] += frequency
    return result


def suffix_masks(classes):
    """One bit per suffix class, with its frequency in binary bit planes."""
    size = (len(classes) + 7)//8
    present = {}
    repeated = {}
    planes = [bytearray(size) for _ in range(max(classes.values()).bit_length())]
    for i, (group, frequency) in enumerate(classes.items()):
        byte, offset = divmod(i, 8)
        bit = 1 << offset
        for item in group:
            state, many = divmod(item, 2)
            if state not in present:
                present[state] = bytearray(size)
                repeated[state] = bytearray(size)
            present[state][byte] |= bit
            if many:
                repeated[state][byte] |= bit
        for row in planes:
            if frequency & 1:
                row[byte] |= bit
            frequency >>= 1

    def pack(row):
        return int.from_bytes(row, "little")

    masks = {q: (pack(row), pack(repeated[q])) for q, row in present.items()}
    return masks, tuple(map(pack, planes))


def join_heights(prefixes, suffixes):
    """Count all matched heights and those with one nonnegative word.

    For each prefix class, a suffix class has at least two matches if
    a common state occurs twice on either side or two distinct common
    states match. Each height has one specific prefix/suffix split.
    The equality w=2**r holds exactly when the maximum summand is the
    only summand, which is the unique-match condition.
    """
    masks, planes = suffix_masks(suffixes)

    def count(mask):
        return sum((mask & plane).bit_count() << i
                   for i, plane in enumerate(planes))

    total = multiple = 0
    for group, frequency in prefixes.items():
        seen = twice = 0
        for item in group:
            state, many = divmod(item, 2)
            match, repeat = masks.get(state, (0, 0))
            twice |= match if many else repeat | (seen & match)
            seen |= match
        if seen:
            total += frequency * count(seen)
        if twice:
            multiple += frequency * count(twice)
    return total, total - multiple


def support_counts(last):
    """Move both cuts monotonically so one run covers all smaller n."""
    prefixes = suffixes = {(0,): 1}
    i = j = 0
    for n in range(1, last + 1):
        # About 45 percent of bits on the high side keeps the two
        # dictionaries of comparable size. Any cut gives the same count.
        cut = 2*((9*n + 10)//20)
        while i < cut:
            prefixes = advance(prefixes, forward, last)
            i += 1
        while j < 2*n - cut:
            suffixes = advance(suffixes, backward, last)
            j += 1
        yield n, join_heights(prefixes, suffixes)


def certify_peak(last):
    """Verify the unique maximum weight 2**n for all requested n.

    After one height bit the only possible states are (1,0) and (1,1).
    For 2*s-1 remaining bits, bound completion weights by choosing the
    next two height bits together, then allowing each successor its own
    optimal continuation. This relaxation is an upper bound. Charge 2
    for a return to slope zero. At odd starting slopes such a return
    can only occur on the first bit of a pair.
    """
    # One final bit can balance only (1,1), using height bit 0.
    low, high = RADIX, RADIX+1
    previous = {high: 2}
    check([(z, u) for z, u in forward(high) if u == 0] == [(0, 0)]
          and all(u != 0 for _, u in forward(low)), "base case for peak")
    for s in range(2, last+1):
        current = {}
        for d in range(1, last+1, 2):
            for k in range(d+1):
                q = d*RADIX + k
                costs = [0, 0, 0, 0]
                for first, mid in forward(q):
                    if mid >= (last+1)*RADIX:
                        continue
                    for second, dest in forward(mid):
                        weight = 2 if mid == 0 else 1
                        costs[2*first+second] += weight * previous.get(dest, 0)
                current[q] = max(costs)
                if q == high:
                    target = 1 << s
                    check(costs[1] == target and max(costs[0], *costs[2:]) < target,
                          f"n={s}: upper bound or uniqueness failed at (1,1)")
                elif q == low:
                    check(current[q] < (1 << (s-1)),
                          f"n={s}: half bound failed at (1,0)")
                else:
                    check(current[q] <= (1 << (s-1)),
                          f"n={s}: half bound failed at {(d, k)}")
        previous = current
    # The only maximizing height starts with 1 and must follow 01
    # repeatedly from (1,1), returning there with weight factor two.
    # It ends with 0, so its bits are (10)**n. Its nonnegative
    # horizontal word (01)**n has n returns and reaches the bound.
    step = [(mid, dest) for a, mid in forward(high) if a == 0
            for b, dest in forward(mid) if b == 1]
    check(step == [(0, high)], "maximizing two-bit transition")


def main():
    files = {n: TABLES / f"n{n:02d}.tsv" for n in range(1, LIMIT+1)}
    rows = {n: read_histogram(path, n) for n, path in files.items()
            if path.is_file()}
    check(rows, f"No count tables in {TABLES}")
    last = max(rows)
    missing = sorted(set(range(1, last+1)) - rows.keys())
    if missing:
        print("Skipped missing levels", missing, flush=True)

    certify_peak(last)
    second = signed_moments(last, 2)
    third = signed_moments(last, 3)
    print("n\tbins\theights\tw=2^r\tmax_w\tat_max\tsum_w\tsum_w2\tsum_w3\tfull_table",
          flush=True)
    for n, (count, unique) in support_counts(last):
        if n not in rows:
            continue
        hist = rows[n]
        maximum = max(w for w, _ in hist)
        at_max = sum(f for (w, r), f in hist.items() if w == maximum)
        heights = sum(hist.values())
        equal = sum(f for (w, r), f in hist.items() if w == (1 << r))
        moments = [sum(w**p * f for (w, r), f in hist.items())
                   for p in (1, 2, 3)]
        for name, actual, expected in (
            ("distinct heights", heights, count),
            ("equal weights", equal, unique),
            ("maximum", maximum, 1 << n),
            ("maximum frequency", at_max, 1),
            ("maximum returns", hist.get((1 << n, n)), 1),
            ("first moment", moments[0], comb(2*n, n)),
            ("second moment", moments[1], second[n]),
            ("third moment", moments[2], third[n]),
        ):
            check(actual == expected,
                  f"n={n} {name}: table gives {actual}, expected {expected}")
        direct = "-"
        if n <= DIRECT_LIMIT:
            independent = tent_histogram(n)
            if hist != independent:
                bad = next(key for key in sorted(independent.keys() | hist.keys())
                           if independent.get(key) != hist.get(key))
                raise ValueError(f"n={n}: full table mismatch at {bad}, "
                                 f"got {hist.get(bad)}, expected {independent.get(bad)}")
            direct = "OK"
        print(n, len(hist), heights, equal, maximum, at_max, *moments, direct,
              sep="\t", flush=True)
    print(f"PASS: {len(rows)} present levels, largest n={last}. "
          f"Full histogram checks only through n={min(DIRECT_LIMIT, last)}.")


if __name__ == "__main__":
    main()
