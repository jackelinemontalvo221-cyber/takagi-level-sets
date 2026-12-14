"""Exact finite-state counts for Cantor sets of countably infinite Takagi levels.

No external packages. The default checks M=12, n=120. The larger certificates in
the accompanying proof use --max-digit 16 --length 500 and --max-digit 18
--length 800. The latter needs appreciably more memory and time.
"""
import argparse
from collections import deque
from math import log2


def transition(offset, main_digit, partner_digit, ticks, unit):
    """Current strip and next strip are both open; offsets use integer units."""
    low = ticks[partner_digit] - 64 * ticks[main_digit - 1]
    high = ticks[partner_digit - 1] - 64 * ticks[main_digit]
    if not low < offset < high:
        return None
    next_offset = 4 * (offset + 64 * ticks[main_digit] - ticks[partner_digit])
    if -32 * unit < next_offset < unit // 2:
        return next_offset, main_digit, partner_digit
    return None


def count_words(max_digit, length):
    unit = 1 << max_digit
    origin = -3 * unit // 2
    ticks = [0, unit // 2]
    ticks.extend(k * (1 << (max_digit - k)) for k in range(2, max_digit + 1))
    states = []
    index = {}
    incoming = []

    def register(state):
        if state not in index:
            index[state] = len(states)
            states.append(state)
            incoming.append([])
        return index[state]

    starts = []
    for partner in range(3, 7):
        first = transition(origin, 9, partner, ticks, unit)
        if first is not None:
            starts.append(register(first))

    # Iteration over the growing list explores every reachable state.
    for number, (offset, main, partner) in enumerate(states):
        for next_main in range(max(3, main - 1), min(max_digit, 2 * main) + 1):
            for next_partner in range(max(3, partner - 1), min(max_digit, 2 * partner) + 1):
                state = transition(offset, next_main, next_partner, ticks, unit)
                if state is not None:
                    incoming[register(state)].append(number)

    terminals = []
    for partner in (3, 4):
        terminal = (origin, 3, partner)
        if terminal in index:
            terminals.append(index[terminal])

    # Only paths that can reach a terminal contribute. This pruning is optional.
    live = set(terminals)
    queue = deque(terminals)
    while queue:
        for previous in incoming[queue.popleft()]:
            if previous not in live:
                live.add(previous)
                queue.append(previous)

    vertices = sorted(live)
    reduced = {vertex: i for i, vertex in enumerate(vertices)}
    edges = [[reduced[i] for i in incoming[v] if i in live] for v in vertices]
    first_vertices = {reduced[i] for i in starts if i in live}
    final_vertices = [reduced[i] for i in terminals]
    counts = [int(i in first_vertices) for i in range(len(vertices))]
    for _ in range(1, length):
        counts = [sum(map(counts.__getitem__, predecessors)) for predecessors in edges]
    return sum(counts[i] for i in final_vertices)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--max-digit", type=int, default=12)
    parser.add_argument("--length", type=int, default=120)
    args = parser.parse_args()
    if args.max_digit < 9 or args.length < 1:
        parser.error("the digit cap must be at least 9 and the length at least 1")
    result = count_words(args.max_digit, args.length)
    parameter = args.max_digit, args.length
    exact = {
        (9, 9): 2,
        (12, 20): 2219731,
        (12, 120): 27119428214866315256479475269372032554300059948182128241667,
    }
    if parameter in exact:
        assert result == exact[parameter]
    bit_lengths = {(16, 500): 904, (18, 800): 1483}
    if parameter in bit_lengths:
        assert result.bit_length() == bit_lengths[parameter]
    print("M =", args.max_digit, "n =", args.length)
    print("N =", result)
    print("N.bit_length() =", result.bit_length())
    if result > 0:
        print("dimension =", log2(result) / (2 * args.length))
