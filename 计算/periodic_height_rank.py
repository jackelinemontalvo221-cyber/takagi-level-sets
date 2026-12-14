"""Exact certificates for Cantor--Bendixson ranks at rational Takagi heights.

The vertical bit word has period n. If its current rotation is alpha and
F_d(t) = k + alpha, the positive continuation has integer part k updated
by the next bit of alpha alone. All possible first returns to slope zero
are tested, and the resulting rank is independently checked against the
full signed horizontal graph at the original rational ordinate.
"""
from collections import Counter
from functools import lru_cache
from fractions import Fraction

from rank_three_6325 import signed_rank


# (rank, slope at upper fork, vertical periodic word, signed graph order)
EXAMPLES = (
    (5, 3, "00000010000010001101001111000011110011110000110111000000101110110001100111110011111111001110100111", 2929),
    (6, 4, "1000000111000010011001010010111111010011100000010000010001101001111000011110011110000110111000000101110110001100111110011111111001110100101011010101100111110100", 2190),
)


class PeriodicHeight:
    def __init__(self, word):
        assert set(word) == {"0", "1"} and len(word) % 2 == 0
        self.word = word
        self.n = len(word)
        self.m = (1 << self.n) - 1
        self.residues = []
        v = int(word, 2)
        for _ in word:
            self.residues.append(v)
            v = 2*v % self.m

    def branch_exits(self, phase, power):
        """All larger exponents differ by an even number."""
        exits = []
        numerator = self.residues[phase] << power
        while 3*numerator <= 2*self.m:
            target = (phase + power) % self.n
            assert numerator == self.residues[target]
            exits.append(target)
            power += 2
            numerator *= 4
        return tuple(exits)

    @lru_cache(maxsize=None)
    def positive(self, phase, d, k):
        seen, forks = {}, []
        while (phase, d, k) not in seen:
            if len(seen) >= 100_000:
                raise RuntimeError("Positive orbit unresolved")
            assert 0 <= k < d
            time = len(seen)
            seen[phase, d, k] = time
            z = 2*k + int(self.word[phase])
            following = (phase + 1) % self.n
            if z >= d+1:
                if z == d+1 and d >= 2:
                    for target in self.branch_exits(following, d+1):
                        forks.append((time, phase, d, target))
                k, d = z-d-1, d-1
            else:
                k, d = z, d+1
            phase = following
        pre = seen[phase, d, k]
        return pre, len(seen)-pre, tuple(forks)

    def verify(self, d):
        k = (d+1-int(self.word[0]))//2
        assert 2*k+int(self.word[0]) == d+1
        height = Fraction(k*self.m+self.residues[0], (1 << d)*self.m)
        stack = set()
        memo = {}

        def rank_of_zero(phase):
            if phase in memo:
                return memo[phase]
            if phase in stack:
                raise ValueError("A cycle through slope zero proves uncountability")
            assert 3*self.residues[phase] <= 2*self.m
            stack.add(phase)
            next_phase = (phase+1) % self.n
            if self.word[phase] == "1":
                rank = max(rank_of_zero(t) for t in self.branch_exits(next_phase, 1))
            else:
                rank = rank_of_positive(next_phase, 1, 0)
            stack.remove(phase)
            memo[phase] = rank
            return rank

        def rank_of_positive(phase, d, k):
            pre, period, forks = self.positive(phase, d, k)
            rank = max((rank_of_zero(t)+(i >= pre) for i, _, _, t in forks), default=1)
            print(f"  positive state {(phase, d, k)}, preperiod {pre}, period {period}, "
                  f"forks {forks}, rank {rank}")
            return rank

        rank = rank_of_positive(0, d, k)
        return height, rank, memo


def main():
    for expected, d, word, expected_order in EXAMPLES:
        rot = PeriodicHeight(word)
        height, rank, zero_ranks = rot.verify(d)
        assert rank == expected
        states, graph_rank, cycles = signed_rank(height.numerator, height.denominator,
                                                 band=512, budget=100_000)
        assert states == expected_order and graph_rank == expected
        assert Counter(r for _, _, r in cycles) == {r: 2 for r in range(1, expected+1)}
        assert all(exits == int(r > 1) for _, exits, r in cycles)
        print(f"Rank {rank}: {height}, states {states}, cycle inventory {cycles}, "
              f"attached zero phases {zero_ranks}")


if __name__ == "__main__":
    main()
