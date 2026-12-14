"""Certified lower bounds for the continuum grid proportion in (0,1/2).

Run without -O. All inequalities use integers. See 奇部49的格点比例.md.
"""
from pathlib import Path
from math import isqrt
from struct import Struct

UNIT = 1 << 85
CLASSES = [a for a in range(1,49) if a%7 in (1,2,4)]
HEADER = Struct("<iqq")
ROW = Struct("<ii42q")


def load_bins(path):
    with path.open('rb') as stream:
        cap, states, boundary = HEADER.unpack(stream.read(HEADER.size))
        blocks = []
        expected = 1
        while data := stream.read(ROW.size):
            lo, hi, *values = ROW.unpack(data)
            assert lo == expected and hi == min(cap-1, lo+lo//128)
            assert min(values) >= 0
            blocks.append((lo, hi, values[:21], values[21:]))
            expected = hi+1
        assert expected == cap
    print("Height cap, visited, cut, bins", cap, states, boundary, len(blocks))
    return blocks


def decay(h, j):
    # A lower estimate of exp(-x), with x=j*j*h/(2*(h*h-j*j)).
    if j >= h:
        return 0
    denom = (h*h - j*j) << 13
    v = UNIT*(denom-j*j*h)//denom
    if v <= 0:
        return 0
    for _ in range(12):
        v = (v*v) >> 85
    return v


def bound(blocks, first, last):
    # Uniform for all h in [first,last]. Each of the 21 allowable classes
    # and both exponent parities must pass separately.
    sums = [0]*42
    for lo, hi, evens, odds in blocks:
        weight = decay(first, hi)
        if weight == 0:
            break
        for i, c in enumerate(evens):
            sums[i] += weight*c
        for i, c in enumerate(odds):
            sums[21+i] += weight*c
    center = isqrt(7*UNIT*UNIT//(11*(last+1)))
    return (2*min(sums)*center)//((last-1)*UNIT)


def load_full(path):
    # Same binning convention, independently computed in Python.
    from array import array
    from sys import byteorder
    with path.open("rb") as stream:
        cap, states, boundary = HEADER.unpack(stream.read(HEADER.size))
        table = array("i")
        assert table.itemsize == 4
        table.fromfile(stream, 98*(cap+1))
        assert stream.read(1) == b""
        if byteorder != "little":
            table.byteswap()
    assert min(table) >= 0 and sum(table) == states
    blocks = []
    lo = 1
    while lo < cap:
        hi = min(cap-1, lo+lo//128)
        rows = [[0]*len(CLASSES) for _ in range(2)]
        for j in range(lo, hi+1):
            parity = 1-j%2
            row = rows[parity]
            for rank, a in enumerate(CLASSES):
                u = 98*(j+1) + a + 49*(1-a%2)
                v = 98*(j-1) + a + 49*(1-(a+parity)%2)
                row[rank] += j*(table[u]+table[v])
        blocks.append((lo, hi, *rows))
        lo = hi+1
    print("Height cap, visited, cut, bins", cap, states, boundary, len(blocks))
    return blocks


def small(blocks, h):
    # Exact minimum number of certified points at a small exponent.
    from math import comb
    assert 2 <= h <= 128
    sums = [0]*21
    for lo, hi, evens, odds in blocks:
        if lo >= h:
            break
        assert lo == hi
        row = odds if h % 2 else evens
        mult = comb(h-1, (h-1-lo)//2)
        for i, x in enumerate(row):
            sums[i] += x*mult
    assert not any(z % (h-1) for z in sums)
    return min(sums)//(h-1)


def cover(blocks, lower, upper, denominator, numerator=1):
    worst = (UNIT+1, -1, -1)
    count = 0
    first = lower
    while first <= upper:
        last = min(upper, first*21//20)
        value = bound(blocks, first, last)
        assert value*denominator > numerator*UNIT, (first, last, value, UNIT)
        worst = min(worst, (value, first, last))
        first = last+1
        count += 1
    print(f"h={lower}..{upper}: >{numerator}/{denominator}, {count} groups, "
          f"smallest integer lower bound at h={worst[1]}..{worst[2]}: {worst[0]}/{UNIT}")
    return worst


def main():
    from hashlib import sha256
    folder = Path(__file__).resolve().parent
    small_file = folder / '奇部49逆树_65536.bin'
    assert sha256(small_file.read_bytes()).hexdigest() == (
        '22e2f0446f3a0c48285c77787272ab7ee31b1bd69d035777e2d021a82ca6d759')
    blocks = load_full(small_file)
    counts = [small(blocks,h) for h in range(5,8)]
    assert counts == [2,2,8]
    print('h=5,6,7 minima:', counts)
    cover(blocks, 8, 10**9, 30)
    cover(blocks, 750, 12000, 4)
    big_file = folder / '奇部49逆树分组_1048576.bin'
    assert sha256(big_file.read_bytes()).hexdigest() == (
        'cd1afa8e8efbf7fa8708bb77556ef493f2c38933371cb013424648b06252f4ee')
    large = load_bins(big_file)
    assert all(c <= d for left,right in zip(blocks,large)
               for row,col in zip(left[2:],right[2:]) for c,d in zip(row,col))
    # The last bin of the smaller table may have been cut short.
    assert all(row[:2] == col[:2] for row,col in zip(blocks[:-1],large))
    for h in range(5,16):
        certified = sum(small(large,h-2*j) for j in range((h-5)//2+1))
        assert 27*certified > (2**h+2)//3
    for start,end,den in [(8,10**9,27),(8,10**10,40),(8,10**11,64),
                          (8,10**12,300),(750,12000,4)]:
        low,_,_ = cover(large, start, end, den)
        # Also cover the whole range [0, 2/3] using the first five disjoint bands.
        assert den*low*1023*65536 > UNIT*1024*65538


if __name__ == '__main__':
    main()
