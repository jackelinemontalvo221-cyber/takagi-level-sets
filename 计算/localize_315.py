"""Finite certificate for the 315 table, independent of the census scripts."""
from collections import Counter, defaultdict
from math import gcd

Q = 315

def valid(d, v):
    return d >= 0 and 0 < v <= Q*d + ((2*Q//3) >> d) and gcd(v, Q) == 1

def edges(d, v):
    both = ((d+1, 2*v), (d-1, 2*v-Q*(d+1))) if d else ((1, 2*v),)*2
    return tuple(z for z in both if valid(*z))

def parents(d, v):
    # At slope zero the two reflected branches give the same state.
    if d > 0 and v % 2 == 0 and valid(d-1, v//2):
        yield d-1, v//2
    u = v+Q*(d+2)
    if u % 2 == 0 and valid(d+1, u//2):
        yield d+1, u//2

def graph():
    # 2**(d+1) <= 210 for any branching vertex of slope d>=2.
    states = [(d, v) for d in range(7) for v in range(1, Q*(d+1))
              if valid(d, v) and len(edges(d,v)) == 2]
    seeds = len(states)
    known = set(states)
    for z in states:
        for t in parents(*z):
            assert z in edges(*t)
            if t not in known:
                known.add(t)
                states.append(t)
    print("Reflected branching vertices, inverse closure, max slope:",
          seeds, len(states), max(d for d, _ in states))
    return {s: edges(*s) for s in states}

def reachable(graph, z):
    done = set()
    todo = [z]
    for t in todo:
        if t not in done:
            done.add(t)
            todo.extend(graph.get(t, ()))
    return done

def classify(graph):
    # Every target outside graph has exactly one infinite continuation.
    accessible = {s: reachable(graph,s) for s in graph}
    split, exits = set(), set()
    for s, targets in graph.items():
        assert targets
        internal = sum(s in accessible.get(t, ()) for t in targets)
        if internal >= 2:
            split.add(s)
        if 0 < internal < len(targets):
            exits.add(s)
    inf, continuum = defaultdict(list), defaultdict(list)
    for (d,v), path in accessible.items():
        if path & split:
            continuum[(v%Q,d%2)].append((d,v))
        elif path & exits:
            inf[(v%Q,d%2)].append((d,v))
    return inf, continuum

def main():
    table = graph()
    inf, cont = classify(table)
    assert not (inf.keys() & cont.keys())
    assert set(inf) == {(v, 0) for v in (22,37,88,148,163,277)} | {
        (v, 1) for v in (11,44,74,176,239,296)}
    assert max(d for d, _ in table) == 15
    print("a parity #targets one strictly positive witness pair")
    for (a, r), row in sorted(inf.items()):
        usable = [(d,v) for d,v in row if v < d*Q and
                  (v%2 == 1 if r == 0 else (v%2 == 0 or d > 1))]
        assert usable
        print(a,r,len(row),min(usable))
    print("Continuum classes:",sorted(cont))
    print("Total targets:",sum(map(len,inf.values())),
          "and",sum(map(len,cont.values())))
    return inf, cont

if __name__ == '__main__':
    if not __debug__:
        raise RuntimeError("Run without -O")
    main()
