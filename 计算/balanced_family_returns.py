"""Construct explicitly different return words for y_r = r 2^r/(4^r - 1).

Each admissible K certifies a length-4r return made of two primitive Dyck
words. The literal certificates are rechecked by an independent integer
identity for the scaled Takagi height of their binary left endpoints.
"""
import argparse
from math import log2


def digit_sum_prefix(k):
    """Sum of binary popcounts for 0 <= u < k, by complete bit cycles."""
    total = 0
    bit = 1
    while bit < k:
        blocks, rem = divmod(k, 2*bit)
        total += blocks*bit + max(0, rem-bit)
        bit *= 2
    return total


def longer(word, pairs):
    assert word.endswith("1") and pairs >= 0
    return word[:-1] + "01"*pairs + "1"


def primitive(word):
    balance = 0
    for i,bit in enumerate(word):
        balance += 1 if bit == "0" else -1
        if balance <= 0 and i < len(word)-1:
            return False
    return balance == 0


def scaled_height(word):
    k, n = int(word,2), len(word)
    # Sum distances to multiples of 2^j from the Takagi series at k/2^n.
    total = 0
    for j in range(1,n+1):
        modulus = 1 << j
        residue = k % modulus
        total += min(residue, modulus-residue)
    return total


def candidates(r, max_base):
    by_first_length = {}
    for base in range(3, max_base+1, 2):
        k, rem = divmod(r+2*digit_sum_prefix(base), base)
        if rem or k < base.bit_length() or r <= k or (r-k) % 2:
            continue
        j = (r-k)//2
        digits = format(base-1, "0"+str(k)+"b")
        d = k-2*(base-1).bit_count()
        if d < 1:
            continue
        seed = digits + "1"*d
        if not primitive(seed):
            continue
        left = longer("0"*r + "1"*r, j)
        right = longer(seed, r-j-len(seed)//2)
        word = left + right
        assert len(word)==4*r and primitive(left) and primitive(right)
        assert scaled_height(word)*((1 << (2*r))-1) == ((1 << (4*r))-1)*r*(1 << r)
        by_first_length.setdefault(len(left), (base, left, right))
    return by_first_length


def main():
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("r", type=int)
    cli.add_argument("--max-base", type=int)
    cli.add_argument("--words", action="store_true")
    args = cli.parse_args()
    if args.r < 2:
        cli.error("r >= 2 is required.")
    witnesses = candidates(args.r, args.max_base or args.r)
    print("distinct certified longer return types:",len(witnesses))
    for first,(base,left,right) in sorted(witnesses.items()):
        print("K =",base,"first return =",first,"total length =",len(left)+len(right))
        if args.words:
            print(left,right)
    r = args.r
    phase_seeds = {0: "0"*r + "1"*r}
    for first, (_, _, right) in witnesses.items():
        phase_seeds[first//2-r] = right
    for j, seed in phase_seeds.items():
        for k in phase_seeds:
            block = longer(seed, k)
            assert primitive(block) and len(block) == 2*(r-j+k)
            assert scaled_height(block) == r*(1 << (r+2*k))
    phase_count = len(phase_seeds)
    bound = log2(2*phase_count) / (2*r)
    print("verified transitions among phases:", phase_count*phase_count)
    print("Hausdorff dimension lower bound:", bound)


if __name__ == "__main__":
    main()
