"""Exact arithmetic for the Cantor family of countably infinite Takagi fibers."""

from fractions import Fraction


K0 = (9, 9, 8, 7, 6, 5, 4, 4, 3)
K1 = (9, 8, 7, 6, 6, 5, 4, 4, 3)
P0 = (6, 6, 6, 7, 6, 6, 6, 5, 4)
P1 = (3, 3, 6, 7, 6, 6, 6, 5, 4)
PAIRS = ((K0, P0), (K1, P1))


def t(k):
    return Fraction(k, 2**k)


def inverse_branch(k, height):
    return t(k) + height / 4


def apply_word(word, height):
    for k in reversed(word):
        height = inverse_branch(k, height)
    return height


def fixed_height(word):
    return apply_word(word, Fraction(0)) / (1 - Fraction(1, 4**len(word)))


def conjugacy(height):
    return 64 * height - Fraction(3, 2)


def check_word(word, tail_interval, exit_at_last=False):
    """Check all heights in the closed interval, including both endpoints."""
    low, high = tail_interval
    for i in range(len(word) - 1, -1, -1):
        k = word[i]
        phi_low, phi_high = 4**(k - 1) * low, 4**(k - 1) * high
        if exit_at_last and i == len(word) - 1:
            assert Fraction(1, 6) < phi_low <= phi_high < Fraction(2, 3)
        else:
            assert Fraction(2, 3) < phi_low
        low, high = inverse_branch(k, low), inverse_branch(k, high)
        assert t(k) < low <= high < t(k - 1)
    return low, high


def main():
    interval = tuple(fixed_height(k) for k, _ in PAIRS)
    assert interval == (Fraction(1901, 74898), Fraction(16187, 524286))
    assert apply_word(K0, interval[1]) < apply_word(K1, interval[0])
    transformed = tuple(map(conjugacy, interval))
    assert Fraction(3, 8) < 16 * interval[0] < 16 * interval[1] < Fraction(1, 2)
    assert check_word((3,), transformed) == tuple(16 * w for w in interval)
    for k_word, p_word in PAIRS:
        assert len(k_word) == len(p_word) == 9
        # Equality on two distinct points certifies an affine identity.
        for w in (Fraction(0), Fraction(1)):
            assert conjugacy(apply_word(k_word, w)) == apply_word(p_word, conjugacy(w))
        check_word(k_word, interval, exit_at_last=True)
        check_word(p_word, transformed)
        print("K", k_word, "P", p_word, "fixed height", fixed_height(k_word))
    print("All interval, exit, conjugacy and separation checks passed.")


if __name__ == "__main__":
    main()
