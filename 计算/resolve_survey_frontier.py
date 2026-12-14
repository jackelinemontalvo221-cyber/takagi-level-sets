"""Complete capped Takagi census rows by sharing their graph per denominator.

Input consists of original JSON lines from survey_rational_levels.py. Output
records all rows with a nonempty original frontier even when already known to
be continuum. All reported finite counts are certified by a closed graph.
"""
import argparse
import json
from collections import Counter
from pathlib import Path
from math import gcd

from rational_level_graph import components
from verify_drift_rays import discover_roots


def resolve_denominator(q, numerators, band, budget):
    nodes, edges, terminals, frontier = discover_roots(numerators, q, band, budget)
    ids, groups = components(edges)
    marks = [0] * len(groups)
    points = [0] * len(groups)
    ray_masks = [0] * len(groups)
    ray_ids = {i: 1 << k for k, i in enumerate(terminals)}
    for number in reversed(range(len(groups))):
        cycle = split = outside = False
        marks_here = ray_mask = total = 0
        for i in groups[number]:
            if i in terminals:
                ray_mask |= ray_ids[i]
                total += 1
            inside = 0
            for _, j in edges[i]:
                if j == -1:
                    marks_here |= 1
                    outside = True
                elif ids[j] == number:
                    inside += 1
                else:
                    after = ids[j]
                    assert after > number
                    outside = True
                    marks_here |= marks[after]
                    ray_mask |= ray_masks[after]
                    total += points[after]
            cycle |= inside > 0
            split |= inside == 2
        if split:
            marks_here |= 2
        if cycle and outside:
            marks_here |= 4
        marks[number] = marks_here
        ray_masks[number] = ray_mask
        if not marks_here:
            points[number] = 1 if cycle else total
    rows, distributions = [], Counter()
    ray_roots = [[] for _ in terminals]
    for i, p in enumerate(numerators):
        number = ids[i]
        mark = marks[number]
        if mark & 2:
            kind = "continuum"
        elif mark & 1:
            kind = "unresolved"
        elif mark & 4:
            kind = "countably_infinite"
        else:
            kind = "finite"
        rows.append([p, kind, points[number] if kind == "finite" else None, bool(mark & 1)])
        distributions[kind] += 1
        ray_mask = ray_masks[number]
        while ray_mask:
            lowest = ray_mask & -ray_mask
            ray_roots[lowest.bit_length() - 1].append(p)
            ray_mask -= lowest
    return {"q": q, "band": band, "budget": budget, "states": len(nodes),
            "edges": sum(map(len, edges)), "max_abs_slope": max(abs(d) for d, _ in nodes),
            "frontier_states": len(frontier), "frontier_sample": sorted(frontier)[:8],
            "counts": dict(distributions), "rows": rows,
            "rays": [dict(certificate, numerators=roots)
                     for certificate, roots in zip(terminals.values(), ray_roots)]}


def read_records(paths, max_q):
    inputs = {}
    for path in paths:
        with path.open(encoding="utf-8") as lines:
            for line in lines:
                row = json.loads(line)
                q = row["q"]
                if q > max_q:
                    continue
                if q in inputs:
                    raise ValueError(f"Overlapping input denominators {q}")
                inputs[q] = row
    return inputs


def run(paths, max_q, band, budget, output):
    inputs = read_records(paths, max_q)
    previous = {}
    if output.exists():
        with output.open(encoding="utf-8") as lines:
            for line in lines:
                row = json.loads(line)
                q = row["q"]
                if q in previous or row["band"] != band or row["budget"] != budget:
                    raise ValueError("Incompatible existing supplement.")
                previous[q] = row
    with output.open("a", encoding="utf-8", newline="\n") as sink:
        for q, original in sorted(inputs.items()):
            ps = [p for p, _, _, _, front in original["rows"] if front]
            if not ps:
                continue
            if q in previous:
                if [r[0] for r in previous[q]["rows"]] != ps:
                    raise ValueError("Saved result and source numerators differ.")
                continue
            record = resolve_denominator(q, ps, band, budget)
            sink.write(json.dumps(record, separators=(',', ':')) + "\n")
            sink.flush()
            previous[q] = record
            print(q, record["states"], record["max_abs_slope"], record["frontier_states"], record["counts"], flush=True)
    totals, unresolved, unclosed = Counter(), [], []
    countably_infinite, largest_finite = {}, []
    finite_max = 0
    for q, original in sorted(inputs.items()):
        fixed = {r[0]: r for r in previous.get(q, {}).get("rows", [])}
        expected_ps = {p for p in range(1, 2 * q // 3 + 1) if gcd(p, q) == 1}
        listed_ps = [r[0] for r in original["rows"]]
        if set(listed_ps) != expected_ps or len(listed_ps) != len(expected_ps):
            raise ValueError(f"Incomplete or duplicate original numerators at {q}.")
        for p, kind, n, _, frontier in original["rows"]:
            if frontier:
                old_kind = kind
                p, kind, n, frontier = fixed[p]
                if old_kind == "continuum" and kind != "continuum":
                    raise ValueError("Known branching certificate lost.")
            totals[kind] += 1
            if kind == "unresolved":
                unresolved.append([p, q])
            elif kind == "countably_infinite":
                countably_infinite.setdefault(q, []).append(p)
            elif kind == "finite":
                if n > finite_max:
                    largest_finite = []
                    finite_max = n
                if n == finite_max:
                    largest_finite.append([p, q])
            if frontier:
                unclosed.append([p, q])
    expected_qs = {q for q in range(3, max_q + 1) if q & (q - 1)}
    return {"max_q": max_q, "denominators_read": len(inputs), "counts": totals,
            "missing_denominators": sorted(expected_qs - inputs.keys()),
            "number_of_levels": sum(totals.values()), "unresolved": unresolved, "unclosed": unclosed,
            "countably_infinite_numerators_by_denominator": countably_infinite,
            "largest_finite": {"cardinality": finite_max, "levels": largest_finite},
            "supplement_denominators": len(previous),
            "supplement_levels": sum(len(r['rows']) for r in previous.values()),
            "supplement_states": sum(r['states'] for r in previous.values()),
            "max_states": max(([r["states"], q] for q, r in previous.items()), default=None),
            "max_abs_slope": max(([r["max_abs_slope"], q] for q, r in previous.items()), default=None)}



def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("inputs", nargs='+', type=Path)
    parser.add_argument("--max-q", required=True, type=int)
    parser.add_argument("--band", type=int, default=2048)
    parser.add_argument("--budget", type=int, default=300000)
    parser.add_argument("--out", required=True, type=Path)
    parser.add_argument("--summary", type=Path)
    args = parser.parse_args()
    summary = run(args.inputs, args.max_q, args.band, args.budget, args.out)
    if args.summary is not None:
        args.summary.write_text(json.dumps(summary, indent=2) + "\n", encoding="utf-8")
    print(json.dumps(summary, ensure_ascii=False))


if __name__ == "__main__":
    main()