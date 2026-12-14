"""Knuth §7.2.1.3, answer 83: enumerate first repetitions for p/q = 32/63.

Run with Python 3. Uses only integers and fractions.Fraction.
U and L mean upper and lower row; H and V mean horizontal and vertical.
"""
from fractions import Fraction

Q = 63
TARGET = Fraction(32, Q)
ROOT = ("U", 0, -32)


def successors(state):
    row, a, v = state
    if row == "U":
        candidates = [("H", ("U", a - 1, 2 * v)),
                      ("V", ("L", a + 1, 2 * (Q * a - v)))]
    else:
        candidates = [("H", ("L", a + 1, 2 * v)),
                      ("V", ("U", a - 1, 2 * (Q * a - v)))]
    for edge, new_state in candidates:
        new_row, b, w = new_state
        if new_row == "U" and b >= 0 and -Q < w < Q * b:
            yield edge, new_state
        if new_row == "L" and b >= 1 and 0 < w < Q * (b + 1):
            yield edge, new_state


def first_repetitions():
    # A repeated state stops only its own path. Separate paths may merge.
    pending = [(ROOT, (), "")]
    seen_states = set()
    repetitions = []
    dead_paths = 0
    while pending:
        state, history, moves = pending.pop()
        if state in history:
            start = history.index(state)
            repetitions.append((moves[:start], moves[start:], history, state))
            continue
        seen_states.add(state)
        choices = list(successors(state))
        if not choices:
            dead_paths += 1
        for edge, successor in choices:
            pending.append((successor, history + (state,), moves + edge))
    return sorted(repetitions, key=lambda r: (len(r[0]), len(r[1]))), seen_states, dead_paths


def affine(word):
    # Starting coordinate = offset + scale * final coordinate.
    offset, scale = Fraction(0), Fraction(1)
    for edge in word:
        if edge == "V":
            offset += scale
            scale = -scale
        scale /= 2
    return offset, scale


def exact_takagi(x):
    # Sum dist(2^n x, Z)/2^n by closing the integer remainder cycle.
    modulus = x.denominator
    residue = x.numerator % modulus
    first_seen = {}
    distances = []
    while residue not in first_seen:
        first_seen[residue] = len(distances)
        distances.append(Fraction(min(residue, modulus - residue), modulus))
        residue = 2 * residue % modulus
    start = first_seen[residue]
    period = len(distances) - start
    leading = sum(d / (1 << i) for i, d in enumerate(distances[:start]))
    one_period = sum(d / (1 << i) for i, d in enumerate(distances[start:], start))
    return leading + one_period / (1 - Fraction(1, 1 << period))


def surviving_tails(start):
    # Include all successors first, then remove states with no remaining way forward.
    pending = [start]
    edges = {}
    while pending:
        state = pending.pop()
        if state in edges:
            continue
        edges[state] = list(successors(state))
        pending.extend(target for _, target in edges[state])
    live = set(edges)
    sizes = [len(live)]
    while True:
        kept = {s for s in live if any(t in live for _, t in edges[s])}
        if kept == live:
            break
        live = kept
        sizes.append(len(live))
    return edges, live, sizes


def main():
    repetitions, seen, dead = first_repetitions()
    assert len(seen) == 107 and dead == 9
    assert [(len(p), len(c)) for p, c, _, _ in repetitions] == [
        (0, 6), (0, 18), (51, 18), (57, 18)]
    print(f"Distinct states: {len(seen)}; dead paths: {dead}; first repetitions: {len(repetitions)}")
    merge_state = ("L", 7, 16)
    edges, live, sizes = surviving_tails(merge_state)
    assert min(s[1] for s in edges) == 7
    assert sizes == [71, 68, 66, 64, 62, 60, 58] and merge_state in live
    assert all(sum(t in live for _, t in edges[s]) == 1 for s in live)
    print(f"Unique infinite continuation from {merge_state}; pruning counts: {sizes}")
    for prefix, cycle, history, state in repetitions:
        offset, scale = affine(cycle)
        z = offset / (1 - scale)
        intercept, slope = affine(prefix)
        x = intercept + slope * z
        assert exact_takagi(x) == exact_takagi(1 - x) == TARGET
        print(f"\nLead {len(prefix)}, period {len(cycle)}. Repeated state: {state}")
        print(f"Lead: {prefix or '(empty)'}\nCycle: {cycle}\nz = {z}, x = {x}, 1-x = {1-x}")
        if not prefix:
            continue
        assert state == ("L", 33, 256)
        assert exact_takagi(z) + 33 * z == Fraction(256, Q)
        bits = format((x.numerator << 18) // x.denominator, "018b")
        assert bits[:6] not in ("001011", "110100")
        assert bits not in ("001100000101011111", "110011111010100000")
        merge = history.index(merge_state)
        merge_offset, merge_scale = affine(prefix[:merge])
        lo, hi = sorted((merge_offset, merge_offset + merge_scale))
        assert lo < x < hi
        print(f"Isolating interval: ({lo}, {hi})")
        zero_visits = [(i, s[2]) for i, s in enumerate(history) if s[1] == 0]
        print(f"Steps to L(7,16): {merge}; upper zero visits (step,v): {zero_visits}")
        print(f"First 18 binary digits: {bits}; exact T(x) = {exact_takagi(x)}")


if __name__ == "__main__":
    main()
