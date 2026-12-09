"""An exact evaluation minor for the pooled, unmarked-row-variable Ercan forms."""

from itertools import combinations, permutations, product
from math import prod

P = 1009
H = pow(5, -1, P)
ORDERS = [(0,) + q for q in permutations((1, 2, 3))]
TRIPLES = list(combinations(range(4), 3))
PAIRS = list(combinations(range(4), 2))
MATCHINGS = [(0, 1, 2, 3), (0, 2, 1, 3), (0, 3, 1, 2)]
I = [[int(i == j) for j in range(5)] for i in range(5)]


def inverse(a):
    t = [u[:] + v[:] for u, v in zip(a, I)]
    for j in range(5):
        k = next(k for k in range(j, 5) if t[k][j] % P)
        t[j], t[k] = t[k], t[j]
        h = pow(t[j][j], -1, P)
        t[j] = [x * h % P for x in t[j]]
        for i in range(5):
            if i != j:
                k = t[i][j]
                t[i] = [(x - k * y) % P for x, y in zip(t[i], t[j])]
    return [v[5:] for v in t]


def potts(t):
    return [[t if i == j else 1 for j in range(5)] for i in range(5)]


def invariants(bases):
    inv = [inverse(b) for b in bases]
    dot = [
        [
            sum(inv[i // 5][i % 5][r] * bases[j // 5][r][j % 5] for r in range(5)) % P
            for j in range(25)
        ]
        for i in range(25)
    ]

    def mixed(ids):
        def trace(order):
            vs = [ids[k] for k in order]
            return prod(dot[a][b] for a, b in zip(vs, vs[1:] + vs[:1])) % P

        t2 = {pair: trace(pair) for pair in PAIRS}
        t3 = sum(trace((a, b, c)) + trace((a, c, b)) for a, b, c in TRIPLES)
        t4 = sum(trace(order) for order in ORDERS)
        cyclic = t4 - 3 * H * t3 + 6 * H**2 * sum(t2.values()) - 18 * H**3
        paired = sum((t2[a, b] - H) * (t2[c, d] - H) for a, b, c, d in MATCHINGS)
        return (-200 * cyclic - 40 * paired) % P

    all_p = []
    for omit in range(5):
        kept = [k for k in range(5) if k != omit]
        all_p.append(
            {
                labels: mixed([5 * i + j for i, j in zip(kept, labels)])
                for labels in product(range(5), repeat=4)
            }
        )
    q = sum(v * v for a in all_p for v in a.values()) % P
    same = sum(v**3 for a in all_p for v in a.values()) % P
    distinct = 0
    for labels in product(range(5), repeat=5):
        vals = [all_p[i][labels[:i] + labels[i + 1 :]] for i in range(5)]
        distinct += sum(a * b * c for a, b, c in combinations(vals, 3))
    return [1, q, same, distinct % P]


def determinant(m):
    return sum(
        (-1) ** sum(i > j for k, i in enumerate(p) for j in p[k + 1 :])
        * prod(row[i] for row, i in zip(m, p))
        for p in permutations(range(len(m)))
    )


configs = [
    [I] * 5,
    [I] * 4 + [potts(2)],
    [I] * 4 + [potts(3)],
    [I] * 3 + [potts(2), potts(3)],
]
values = [invariants(cfg) for cfg in configs]
minor = determinant(values) % P
print("Rows (1, quadratic, same-omission cubic, distinct-omission cubic) modulo", P)
for v in values:
    print(*v)
print("Determinant residue", minor)
assert minor != 0
