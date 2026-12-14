"""Finite checks for the return-rank paper, Python >= 3.10.

Run in this directory with -B and assertions enabled. Ordinal suprema and
infinite path arguments are proved separately in the adjoining note.
"""
from collections import Counter, deque
from itertools import permutations
from verify_allaart_counterexample import SIX, OPS, EXPECTED, hits, signed, endpoints

if not __debug__:
    raise RuntimeError("Run without -O")

def table(word, start):
    paths = signed(word, start)
    assert paths == endpoints(word, start)
    assert all(min(0, e) <= h < max(0, e) for e, h in paths.values())
    return [((abs(e), h-min(e, 0)), hits(start[0], len(word), i))
            for i, (e, h) in paths.items()]

def read_generators():
    actions = {}
    for key, word in OPS.items():
        rows = []
        for i, s in enumerate(SIX):
            row = Counter()
            for end, times in table(word, s):
                j = SIX.index(end)
                marked = (key, i, j) in (("j", 0, 3), ("q", 0, 0))
                assert times == ((4,) if marked else ())
                row[j, len(times)] += 1
            assert "".join(sorted(str(t) for (t, _) in row.elements())) == EXPECTED[key][i]
            rows.append(row)
        actions[key] = rows
    return actions

def apply(actions, source, program):
    d = Counter({(source, 0): 1})
    for letter in program:
        out = Counter()
        for (i, w), n in d.items():
            for (j, v), m in actions[letter][i].items():
                out[j, w+v] += m*n
        d = out
    return d

def programs(actions):
    p0 = tuple(range(6))
    words = {p0: ""}
    q = deque([p0])
    while q:
        p = q.popleft()
        for a in "ab":
            nxt = tuple(int(EXPECTED[a][i]) for i in p)
            if nxt not in words:
                words[nxt] = words[p] + a
                q.append(nxt)
    assert len(words) == 720
    code = {}
    for name, src, dst, undo in (("j",0,1,(2,3,0,1,4,5)),
                                 ("q",0,3,(0,2,3,1,5,4)),
                                 ("z",2,0,(0,1,4,3,2,5))):
        fix = words[tuple(undo.index(i) for i in p0)]
        for s, t in permutations(p0, 2):
            p = next(p for p in words if p[s]==src and p[t]==dst)
            word = words[p]+name+fix+words[tuple(p.index(i) for i in p0)]
            for i in p0:
                expected = Counter({(i,0):1}) if s != i else {
                    "j":Counter({(s,0):1,(t,1):2}),
                    "q":Counter({(s,1):2,(t,0):1}),
                    "z":Counter({(t,0):1})}[name]
                assert apply(actions,i,word) == expected
            code[name,s,t] = word
    return code

def stage(code, i, n):
    return code["j",i,5]+code["q",5,i+1]*n+code["z",5,i+1]

def binary_prefix(code, m, rounds, shift=0):
    assert 1 <= m <= 4 and rounds >= 1 and shift >= 0
    return "10"*shift+"01"+"".join(OPS[c] for n in range(1,rounds+1)
                                for i in range(m) for c in stage(code,i,n))

def verify():
    actions = read_generators()
    code = programs(actions)
    print("30 rows, 720 permutations, 90 directed operations: OK")
    for n in (1,2,3,10,31):
        for i in range(4):
            expected = Counter({(i,0):1, (i+1,n+1):2**(n+1)})
            expected.update({(i+1,h):2**h for h in range(1,n+1)})
            assert apply(actions, i, stage(code, i, n)) == expected
    print("20 exit sections with every return multiplicity: OK")
    for m in range(1,5):
        prefix = binary_prefix(code, m, 2)
        print("m =",m,"first two rounds, bits =",len(prefix), "first 42 =",prefix[:42])
    for k in range(2,21):
        # Quaternary 3 0^k with the high bit of the initial 3 in the
        # starting state. One trailing 1 certifies that no endpoint remains.
        w = "1"+"00"*k+"1"
        check = Counter(table(w, SIX[0]))
        expected = Counter({((2*(k+1),1),()):1})
        expected.update({((2*(k+1-h),1),(2*h,)):2 for h in range(2,k+1)})
        assert check == expected
    print("19 long zero-run tests including delayed first returns: OK")

if __name__ == "__main__":
    verify()

