"""Certify the first odd denominator part with a transcendental fiber dimension.

For rational heights with odd part q<51, the dimensions at all 2^h*q come
from the pure odd denominator q. In the canonical graph (nonnegative surplus)
a zero-slope step has weight two, the two possible excursion signs. For a
simple cycle the dimension is the number of zero states divided by its length.
The single branching recurrent component at 8/51 has two first-return words.
"""
from collections import defaultdict
from fractions import Fraction
from math import gcd

from local_level_graph import plus_graph
from rational_level_graph import components


def small_dimensions(q):
    ps = [p for p in range(1, 2*q//3+1) if gcd(p,q) == 1]
    nodes, edges, _, roots = plus_graph(ps, q, 2048, 300000)
    membership, groups = components(edges)
    dims = [Fraction(0)] * len(groups)
    for i in reversed(range(len(groups))):
        group = groups[i]
        internal = sum(membership[j]==i for k in group for _,j in edges[k])
        zeros = sum(nodes[k][0]==0 for k in group)
        assert internal == 0 or internal == len(group), (q, group)
        downstream = [dims[membership[j]] for k in group for _, j in edges[k] if membership[j] != i]
        own = Fraction(zeros,len(group)) if internal else Fraction(0)
        dims[i] = max([own] + downstream)
    return {p:dims[membership[k]] for p,k in zip(ps,roots) if dims[membership[k]]}


def verify_51():
    nodes, edges, _, _ = plus_graph([8], 51, 2048, 300000)
    ids, groups = components(edges)
    start = nodes.index((1, 55))
    group = groups[ids[start]]
    internal = lambda k: [(b,j) for b,j in edges[k] if ids[j]==ids[k]]
    assert {k for k in group if len(internal(k))==2} == {start}
    for i,g in enumerate(groups):
        if i != ids[start]:
            assert not any(nodes[k][0]==0 and internal(k) for k in g)
            assert all(len(internal(k))<=1 for k in g)
    returns = []
    for b,k in internal(start):
        word = str(b)
        zeroes = []
        while k != start:
            if nodes[k][0]==0:
                zeroes.append(nodes[k][1])
            (b,k), = internal(k)
            word += str(b)
        returns.append((word,zeroes))
    assert returns == [("01101001",[32,26]), ("1000001111101001",[8,32,26])]
    return returns


def main():
    nonzero = {q:d for q in range(3,51,2) if (d:=small_dimensions(q))}
    expected = {3:Fraction(1,2),13:Fraction(1,6),15:Fraction(1,4),
                17:Fraction(1,8),21:Fraction(1,6),33:Fraction(1,10),49:Fraction(1,42)}
    assert set(nonzero) == set(expected)
    for q,data in nonzero.items():
        assert set(data.values()) == {expected[q]}
        print(q, expected[q], list(data))
    print("8/51 weighted first returns:",verify_51())


if __name__ == "__main__":
    main()
