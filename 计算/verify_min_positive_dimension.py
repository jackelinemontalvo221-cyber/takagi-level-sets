"""All positive rational-level dimensions for odd denominator part <=1023
are at least dim L(3/251). Certify the minimum without floating point.
"""
from collections import Counter, deque
from math import gcd

from local_level_graph import plus_graph
from rational_level_graph import components


def internal_graph(nodes, edges, labels, number, group):
    return {i:[j for _,j in edges[i] if labels[j] == number] for i in group}


def positive_cycle(nodes, internal, zeroes):
    """A single cycle with one free direction per zero suffices."""
    for start in zeroes:
        queue = deque([(start,0,0)])
        seen = {start}
        while queue:
            k,n,z = queue.popleft()
            z += nodes[k][0] == 0
            for j in internal[k]:
                if j == start and 400*z >= n+1:
                    return True
                if j not in seen:
                    seen.add(j)
                    queue.append((j,n+1,z))
    return False


def corridors(nodes, internal):
    anchors = {k for k,row in internal.items() if len(row)>1}
    rows = {}
    for root in anchors:
        row = []
        for j in internal[root]:
            length, zero_count = 1, int(nodes[root][0]==0)
            while j not in anchors:
                length += 1
                zero_count += nodes[j][0]==0
                j, = internal[j]
            row.append((j,length,zero_count))
        rows[root] = row
    return rows


def return_lower_bound(rows, numerator, denominator):
    for start in rows:
        stack = [(start,0,0,())]
        words = []
        while stack:
            i,n,z,history = stack.pop()
            for j,length,multiplicity in rows[i]:
                nn,zz = n+length,z+multiplicity
                if j==start:
                    words.append((nn,zz))
                elif len(history)<8 and history.count(j)<2:
                    stack.append((j,nn,zz,history+(j,)))
        L = max((n for n,z in words), default=0)
        total = sum((1<<z)*numerator**n*denominator**(L-n) for n,z in words)
        if total >= denominator**L:
            return True
    return False


def mark(q, nodes, edges, labels, index, group):
    zeroes = [k for k in group if nodes[k][0] == 0]
    if not zeroes:
        return 0
    internal = internal_graph(nodes,edges,labels,index,group)
    count = sum(map(len,internal.values()))
    if not count:
        return 0
    if count == len(group):
        if 400*len(zeroes) >= len(group):
            return 2
        raise AssertionError(("small simple component",q,len(group),len(zeroes)))
    if len(group)<=400 or positive_cycle(nodes,internal,zeroes):
        return 2
    rows = corridors(nodes,internal)
    if return_lower_bound(rows,99826,100000):
        return 2
    if q==251 and len(rows)==1:
        k,=rows
        assert sorted((n,z) for _,n,z in rows[k])==[(650,1),(700,0)]
        return 1
    raise AssertionError(("unclassified component",q,len(group),len(rows)))


def main():
    assert 2*99826**400 < 100000**400 < 2*99827**400
    assert 2*99827**650*100000**50+99827**700 < 100000**700
    counts = Counter()
    small = []
    for q in range(3,1024,2):
        ps = [p for p in range(1,2*q//3+1) if gcd(p,q)==1]
        nodes,edges,_,roots = plus_graph(ps,q,2048,400000)
        ids,groups = components(edges)
        marks = [0]*len(groups)
        for index in reversed(range(len(groups))):
            group = groups[index]
            own = mark(q,nodes,edges,ids,index,group)
            downstream = {ids[j] for k in group for _,j in edges[k] if ids[j]!=index}
            marks[index] = max([own]+[marks[j] for j in downstream])
        for p,k in zip(ps,roots):
            status=marks[ids[k]]
            counts[status]+=1
            if status==1:
                small.append((p,q))
    assert (3,251) in small
    print("Counts for pure odd denominators: zero, minimum, >=1/400:",dict(sorted(counts.items())))
    print("All pure heights attaining the minimum:",small)


if __name__ == "__main__":
    main()
