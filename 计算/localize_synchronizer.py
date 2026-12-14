"""Synchronize every interior state of even slope at most 1024.

The finite word found here ends at (2,1). No pair of consecutive zeroes
occurs, so any possible overflow alternative from a positive interior
state is killed before the next block. Its final digit is 1, and a contact
on that last step would leave integer part zero, not one.
"""
from collections import deque
from hashlib import sha256

ANCHOR = (2, 1)
TOKENS = ("11", "01", "101111")
LIMIT = 1024
SEARCH_LIMIT = 1536


def step(state, bit):
    d, k = state
    z = 2*k + bit
    if z <= d:
        return d+1, z
    return d-1, z-d-1


def predecessors(state, bit):
    d, k = state
    if d > 1 and k % 2 == bit:
        yield d-1, k//2
    if (k+d) % 2 == bit:
        yield d+1, (k+d+2)//2


def undo(state, token):
    states = [state]
    for bit in reversed(token):
        states = [s for t in states for s in predecessors(t, int(bit))]
    return states


def routes_to_anchor():
    # This search bound is used only to find the word. The separate
    # forward test has no bound on intermediate slopes.
    route = {ANCHOR: None}
    queue = deque([ANCHOR])
    while queue:
        target = queue.popleft()
        for token in TOKENS:
            for source in undo(target, token):
                if source[0] <= SEARCH_LIMIT and source not in route:
                    route[source] = (token, target)
                    queue.append(source)
    return route


def all_starts():
    return {(d, k) for d in range(2, LIMIT+1, 2) for k in range(d)}


def construct():
    route = routes_to_anchor()
    live = all_starts()
    sequence = []
    while live != {ANCHOR}:
        chosen = max(live)
        pieces = []
        while chosen != ANCHOR:
            token, chosen = route[chosen]
            pieces.append(token)
        before = len(live)
        sequence.extend(pieces)
        for bit in ''.join(pieces):
            live = {step(s, int(bit)) for s in live}
        assert ANCHOR in live and len(live) < before
    return ''.join(sequence)


def audit(word):
    # This version uses a separate split into two sets, one per horizontal
    # digit. Distinct states can coincide and are merged after every step.
    assert word.endswith("1") and "00" not in word and len(word) % 2 == 0
    live = all_starts()
    assert len(live) == 262656
    for digit in word:
        bit = int(digit)
        following = set()
        for d, k in live:
            a = 2*k + bit
            if 0 <= a < d+1:
                following.add((d+1, a))
            b = a-d-1
            if 0 <= b < d-1:
                following.add((d-1, b))
        live = following
    assert live == {ANCHOR}
    digest = sha256(word.encode('ascii')).hexdigest()
    print("input states:", 262656, "terminal states:", live)
    print("length:", len(word), "SHA-256:", digest)
    assert len(word) == 50432
    assert digest == "b7c44635e2e7aefce955a1577635a37c1fd93b9a2f58813572151358e8ae37f6"


if __name__ == "__main__":
    for token in TOKENS:
        state = ANCHOR
        for digit in token:
            state = step(state, int(digit))
        assert state == ANCHOR
    audit(construct())
