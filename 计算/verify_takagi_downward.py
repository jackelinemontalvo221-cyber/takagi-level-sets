"""Exact finite check for the downward predecessor lemma. No dependencies."""


def step(j, v, beta):
    n = 4 * v + 2 * beta
    if n <= j:
        return j + 1, n
    if n <= 2 * j:
        return j, n - j - 1
    if n <= 3 * j:
        return j, n - 2 * j - 1
    return j - 1, n - 3 * j - 1


def predecessors(j, v):
    if j > 1 and v % 2 == 0:
        yield "D", j - 1, v // 4
    if (v + j + 1) % 2 == 0:
        yield "A", j, (v + j + 1) // 4
    if v % 2 == 1:
        yield "B", j, (v + 2 * j + 1) // 4
    if (v + j) % 2 == 0:
        yield "U", j + 1, (v + 3 * j + 4) // 4


def route(J, a):
    """Find a reverse descent within seven steps. A missing route proves nothing."""
    base = 6 * J - 1
    layer = {(base, 4 * J - 1 - a): ""}
    for _ in range(7):
        next_layer = {}
        for (j, v), word in layer.items():
            for op, e, w in predecessors(j, v):
                assert 0 <= w < e
                assert (j, v) in (step(e, w, 0), step(e, w, 1))
                if e < base:
                    return word + op
                if e <= base + 2:
                    next_layer[e, w] = word + op
        layer = next_layer
    return None


def main():
    if not __debug__:
        raise RuntimeError("Run without -O")
    # For each residue use a positive representative >= 4.
    exceptions = []
    for q in range(4096):
        J = 4096 + q
        if route(J, 0) or route(J, 2):
            continue
        if not (route(J, 8) and route(J, 10)):
            exceptions.append(q)
    assert exceptions == [3641], exceptions
    print("Exceptional residues modulo 4096:", exceptions)
    for J in (1, 2, 3):
        result = route(J, 0)
        assert result is not None
        print("J =", J, "route:", result)


if __name__ == "__main__":
    main()

