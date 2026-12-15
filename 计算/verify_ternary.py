"""Finite certificate for the ternary Delange fibre covering bound.

Run with Python 3.10+. No input files, third-party modules or writes.
A state is (d, h), with d >= 0 and 0 <= h <= d. Row weights count
multiplicities, so two different suffixes are never merged as cases.
"""

from collections import Counter

State = tuple[int, int]
Row = Counter[State]
ROOT = (0, 0)
MAX_SMALL_SLOPE = 4
DEPTH = 8


def predecessor_row(row: Row, z: int) -> Row:
    """Extend a fixed suffix one vertical digit to the left."""
    out: Row = Counter()
    for (d, h), weight in row.items():
        for parent, numerator, factor in (
            (d - 1, h - z, 2 if d == 1 else 1),
            (d, h + d + 1 - z, 1),
            (d + 1, h + 2 * d + 3 - z, 1),
        ):
            if numerator % 3 == 0 and 0 <= numerator <= 3 * parent:
                out[parent, numerator // 3] += factor * weight
    return out


def certified(row: Row, depth: int, target_slope: int) -> bool:
    """Test a + b*sqrt(2) <= sqrt(2)**(depth + (target_slope != 0))."""
    a = row[ROOT]
    b = sum(row.values()) - a
    diff = (1 << (depth + int(target_slope != 0))) - a * a - 2 * b * b
    return diff >= 0 and diff * diff >= 8 * a * a * b * b


def audit_forward(row: Row, prev: Row, z: int) -> None:
    """Reconstruct the whole predecessor row by the forward formula."""
    limit = max(d for d, _ in row) + 1
    expected: Row = Counter()
    for d in range(limit + 1):
        for h in range(d + 1):
            for b in range(3 if d else 2):
                new_d = d + 1 - b
                new_h = 3 * h + z - d * b - b * (3 - b) // 2
                if 0 <= new_h <= new_d:
                    w = row[new_d, new_h]
                    if w:
                        expected[d, h] += (2 if d == 0 and b == 0 else 1) * w
    if expected != prev:
        raise ArithmeticError(f"forward mismatch: {row}, {z}")


def main() -> None:
    active = [(d, Counter({(d, h): 1}))
              for d in range(MAX_SMALL_SLOPE + 1) for h in range(d + 1)]
    counts = [len(active)]
    tested = 0
    print(f"depth=0 active={len(active)}")
    for depth in range(1, DEPTH + 1):
        pending = []
        for target, row in active:
            for z in range(3):
                prev = predecessor_row(row, z)
                audit_forward(row, prev, z)
                # When the suffix is the entire word, only the root feeds it.
                if prev[ROOT] ** 2 > (1 << (depth + int(target != 0))):
                    raise ArithmeticError("terminal root coefficient too large")
                tested += 1
                if not certified(prev, depth, target):
                    pending.append((target, prev))
        counts.append(len(pending))
        print(f"depth={depth} tested={3 * len(active)} active={len(pending)}")
        active = pending
        if not active:
            break
    if active:
        raise ArithmeticError("unresolved suffixes at the depth limit")
    print(f"OK: active counts {counts}, {tested} exact comparisons")


if __name__ == "__main__":
    main()
