"""Certify a local dimension bound for countably infinite Takagi level sets.

The default M=12 and n=20 checks 2,219,731 candidate pairs. For a fast
cross-check, use --length 12. No dependencies beyond the adjacent script and
the Python standard library are needed.
"""
import argparse
from math import log2

from count_countable_height_blocks import transition


def compatible_numerators(max_digit, length):
    """Generate c for each length-n compatible pair; its map is (c/2+w)/4**n."""
    unit = 1 << max_digit
    ticks = [0, unit // 2]
    ticks.extend(k * (1 << (max_digit - k)) for k in range(2, max_digit + 1))
    origin = -3 * unit // 2
    states = []
    numbers = {}
    edges = []

    def register(state):
        if state not in numbers:
            numbers[state] = len(states)
            states.append(state)
        return numbers[state]

    starts = []
    for partner in range(3, 7):
        state = transition(origin, 9, partner, ticks, unit)
        if state is not None:
            starts.append(register(state))
    for offset, main, partner in states:
        row = []
        for k in range(max(3, main - 1), min(max_digit, 2 * main) + 1):
            for p in range(max(3, partner - 1), min(max_digit, 2 * partner) + 1):
                successor = transition(offset, k, p, ticks, unit)
                if successor is not None:
                    row.append((register(successor), 8 * ticks[k]))
        edges.append(row)

    # options[r][i] contains exactly the choices allowing a terminal in r steps.
    ends = [(origin, 3, p) for p in (3, 4)]
    viable = {numbers[state]: () for state in ends if state in numbers}
    options = [viable]
    for _ in range(1, length):
        next_viable = {}
        for i, row in enumerate(edges):
            choices = [(j, h) for j, h in row if j in viable]
            if choices:
                next_viable[i] = choices
        options.append(next_viable)
        viable = next_viable

    def generate(i, remaining, translation):
        if remaining == 0:
            assert translation % unit == 0
            numeral = translation // unit
            assert numeral % 4 == 3
            yield numeral
            return
        for j, step in options[remaining][i]:
            yield from generate(j, remaining - 1, 4 * translation + step)

    for i in starts:
        if i in viable:
            yield from generate(i, length - 1, 8 * ticks[9])


def possible_zero_starts(word_length, numeral):
    """Reverse all paths that can hit zero at an even step within one word.

    The unknown raw tail beyond the word is 2*w in [3/64,4/64]. Each interval
    test may retain an extra predecessor, but can never remove a real one.
    """
    active = set()
    for position in range(word_length, 0, -1):
        tail_length = word_length - position
        bit = (numeral >> tail_length) & 1
        tail = numeral % (1 << tail_length)
        # At slope zero the offset is 0 or 1, with the parity of the last bit.
        if position % 2 == 0:
            if bit == 0 or 3 * (64 * tail + 3) <= 64 * (1 << tail_length):
                active.add((0, bit))

        tail_length += 1
        denominator = 64 << tail_length
        remainder = 64 * (numeral % (1 << tail_length))
        predecessors = set()
        for slope, offset in active:
            if offset % 2 != bit:
                continue
            half = (offset - bit) // 2
            choices = ((slope - 1, half), (slope + 1, half + slope + 2))
            for previous, initial in choices:
                d, z = (previous, initial) if previous >= 0 else (-previous, initial - 2 * previous)
                if z * denominator + remainder + 4 < 0:
                    continue
                excess = (z - 2 * d) * denominator + remainder + 3
                if excess * (3 << d) > 4 * denominator:
                    continue
                predecessors.add((previous, initial))
        active = predecessors
    return {(d, z) for d, z in active if d >= 0 and z % 4 == 3}


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--max-digit", type=int, default=12)
    parser.add_argument("--length", type=int, default=20)
    args = parser.parse_args()
    if args.max_digit < 9 or args.length < 1:
        parser.error("the digit cap must be at least 9 and the length at least 1")
    total = accepted = 0
    for c in compatible_numerators(args.max_digit, args.length):
        total += 1
        if possible_zero_starts(2 * args.length, c) <= {(2, 3)}:
            accepted += 1
    expected = {
        (12, 12): (106, 106),
        (12, 17): (56427, 55994),
        (12, 18): (192430, 190752),
        (12, 20): (2219731, 2197467),
    }
    if (args.max_digit, args.length) in expected:
        assert (total, accepted) == expected[args.max_digit, args.length]
    print("compatible", total, "safe", accepted)
    if accepted:
        print("local subset dimension", log2(accepted) / (2 * args.length))
