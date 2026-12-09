"""Integer group-algebra and placement multiplicities for the analytic bound."""

from collections import Counter
from itertools import permutations

P = list(permutations(range(5)))
unit = P[0]


def compose(a, b):
    return tuple(a[j] for j in b)


def sign(p):
    return (-1) ** sum(x > y for i, x in enumerate(p) for y in p[i + 1 :])


def orbit(p, i):
    seen = set()
    while i not in seen:
        seen.add(i)
        i = p[i]
    return seen


five = [p for p in P if len(orbit(p, 0)) == 5]
trans = [p for p in P if sum(x != i for i, x in enumerate(p)) == 2]
assert (len(five), len(trans)) == (24, 10)


def conv(a, b):
    out = Counter()
    for p, c in a.items():
        for q, d in b.items():
            out[compose(p, q)] += c * d
    return {p: c for p, c in out.items() if c}


# N=3(4I-A5+2A2+40 P_sign), with P_sign the sign projector.
n = Counter({p: sign(p) for p in P})
n[unit] += 12
for p in five:
    n[p] -= 3
for p in trans:
    n[p] += 6
a = n.copy()
a[unit] -= 24
b = n.copy()
b[unit] -= 60
assert conv(conv(n, a), b) == {}
assert all(n[p] == n[tuple(p.index(i) for i in unit)] for p in P)
print("Integer convolution N(N-24I)(N-60I)=0; N is self-adjoint.")

counts = Counter()
rectangles = 0
for p in P:
    if any(i == v for i, v in enumerate(p)):
        continue
    for q in P:
        used = [{i, p[i], q[i]} for i in unit]
        if any(len(e) != 3 for e in used):
            continue
        edges = [tuple(sorted(set(unit) - e)) for e in used]
        if len(set(edges)) < 5:
            continue
        rectangles += 1
        rowmaps = [r for r in P if all(x in e for x, e in zip(r, edges))]
        assert len(rowmaps) == 2
        for xlabels in P:
            inv = tuple(xlabels.index(i) for i in unit)
            counts[tuple(sorted(compose(r, inv) for r in rowmaps))] += 1
expected = {tuple(sorted((p, compose(p, c)))) for p in P for c in five}
assert rectangles == 432 and set(counts) == expected and set(counts.values()) == {36}
print("432 connected rectangles, 1440 unordered cycle pairs, multiplicity 36 per pair.")
