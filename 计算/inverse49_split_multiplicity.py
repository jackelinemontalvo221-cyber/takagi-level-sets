"""Check the split binary code across preperiod and period with signed graphs."""

from fractions import Fraction
from math import gcd

from inverse49_binary_multiplicity import G, H, X, Z, code, signed_check
from inverse49_period_multiplicity import A, B, C, O, move


F = "00011110011110111111"


def split_data(m, j, h, core=C):
    """Return the period after rotation, the digit prefix and the remaining length."""
    assert 1 <= j < m.bit_length()
    p = "".join(H[(m >> i) & 1] for i in range(j))
    loss = 1
    if h % 2 == 0:
        p += F
        loss = 6
    remaining = h + loss - len(p)
    assert remaining >= 2 and remaining % 2 == 0
    return code(m >> j) + core + Z + G, p, remaining


def fraction_data(period):
    u, q = int(period, 2), (1 << len(period)) - 1
    return u, q, q // gcd(u, q)


def plain(m, j, h, core=C):
    """Vertical entry using only repetitions of 01."""
    period, p, length = split_data(m, j, h, core)
    u, q, odd = fraction_data(period)
    w = "01" * (length // 2) + p
    v = Fraction(int(w, 2) * q + u, q << len(w))
    assert v.denominator == odd << h
    return v


def horizontal(m, j, h, core=C):
    """One explicit horizontal entry with all independent choices set to 01."""
    period, p, length = split_data(m, j, h, core)
    u, q, odd = fraction_data(period)
    k = 6
    mid = length - 4 - 2 * k
    assert mid >= 0 and mid % 2 == 0
    word = "00" + "0" * k + "01" * (mid // 2) + "1" * k + "01"
    slope = height = 0
    for bit in map(int, word):
        height = 2 * height + bit * (slope + 1)
        slope += 1 - 2 * bit
        assert slope > 0
    assert slope == 2
    num = ((height + 1) * q << len(p)) + int(p, 2) * q + u
    y = Fraction(num, q << (len(word) + len(p)))
    assert y.denominator == odd << h
    return y


def verify():
    assert len(F) == 20 and F.endswith("0111111")
    for s in (A, B, X):
        assert move(s, F) == {s: 1}
    for block in H:
        assert block.endswith("01")
    assert G.endswith("1111111")
    count = 0
    for m in (2, 3, 5, 37, 171, (1 << 24) + 19):
        for j in range(1, m.bit_length()):
            for h in (26*j + 40, 26*j + 41):
                for scheme in (plain, horizontal):
                    y = scheme(m, j, h)
                    _, amount = signed_check(y)
                    assert amount == 2 * m
                    count += 1
    print("Verified split transfers, valuations and", count, "full signed graphs.")


if __name__ == "__main__":
    verify()
