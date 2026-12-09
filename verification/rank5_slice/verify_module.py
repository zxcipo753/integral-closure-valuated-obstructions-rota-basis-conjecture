"""Exact rank-five checks for the three monomials and the normal determinants."""

from collections import Counter, deque
from itertools import permutations, product


def sign(p):
    return (-1) ** sum(x > y for i, x in enumerate(p) for y in p[i + 1 :])


def add(*pairs):
    r = Counter()
    for c, v in pairs:
        for key, b in v.items():
            r[key] += c * b
    return {key: a for key, a in r.items() if a}


def multiply(a, b):
    r = Counter()
    for k, v in a.items():
        for h, w in b.items():
            r[tuple(sorted(k + h))] += v * w
    return {key: v for key, v in r.items() if v}


def mon(p):
    return tuple(5 * j + i for j, i in enumerate(p))


def cycles(p):
    seen = set()
    result = []
    for a in range(len(p)):
        if a not in seen:
            c = []
            while a not in seen:
                seen.add(a)
                c.append(a)
                a = p[a]
            result.append(c)
    return result


P = list(permutations(range(5)))
D = {mon(p): sign(p) for p in P}
N = len(P) // 2
small = list(permutations(range(3)))
even = [p for p in small if sign(p) == 1]
odd = [p for p in small if sign(p) == -1]
z = {p: {mon(p + (3, 4)): 1, mon(p + (4, 3)): -1} for p in small}
t = z[even[0]]
r = add((1, D), (-N, t))
u = {p: add((1, z[p]), (-sign(p), t)) for p in small}

# C is the forward cyclic shift. 2*(I+C)^(-1)=I-C+C^2.
B = [[{} for _ in range(3)] for _ in range(3)]
A = [[{} for _ in range(3)] for _ in range(3)]
for i in range(3):
    B[i][i] = u[even[i]]
    B[i][(i + 1) % 3] = add((-1, u[odd[i]]))
for i, j in product(range(3), repeat=2):
    A[i][j] = add(
        (int(i == j), r),
        (-N // 2, B[i][j]),
        (N // 2, B[(i + 1) % 3][j]),
        (-N // 2, B[(i + 2) % 3][j]),
    )
    for parity in (1, -1):
        assert sum(A[i][j].get(mon(p), 0) for p in P if sign(p) == parity) == 0


def times3(p, q):
    return multiply({mon(p): 1}, {mon(q): 1})


w = [times3(odd[0], odd[1]), times3(even[0], odd[1]), times3(even[0], even[1])]
assert len({next(iter(v)) for v in w}) == 3
for i in range(3):
    assert not add(
        (1, multiply(D, w[i])), *[(-1, multiply(A[i][j], w[j])) for j in range(3)]
    )
print("All coefficients of the 3 module identities vanish over Z.")

# Check connectivity and both coefficients of the cofactor on each 5-cycle.
C = [p for p in P if len(cycles(p)) == 1]
for base in (P[0], (1, 0, 2, 3, 4)):
    known = {base}
    todo = deque(known)
    while todo:
        p = todo.popleft()
        for c in C:
            q = tuple(c[j] for j in p)
            if q not in known:
                known.add(q)
                todo.append(q)
    assert len(known) == 60 and all(sign(p) == sign(base) for p in known)
for c in C:
    terms = Counter()
    for mask in product((0, 1), repeat=5):
        rows = tuple(j if s else c[j] for j, s in enumerate(mask))
        if len(set(rows)) < 5:
            continue
        coeff = sign(rows) * (-1) ** sum(mask)
        entries = tuple(c[j] if s else j for j, s in enumerate(mask))
        terms[entries] += coeff
    assert set(terms) == {P[0], c} and abs(terms[c]) == 1 and terms[c] == -terms[P[0]]
print("24 cycle normal determinants and both 60-element parity components verified.")

# A degree-two exponent matrix has a well-defined product of permutation signs.
values = {}
for i, p in enumerate(P):
    for q in P[i:]:
        key = tuple(sorted(mon(p) + mon(q)))
        value = sign(p) * sign(q)
        assert values.setdefault(key, value) == value
assert (
    sum(
        values[tuple(sorted(mon(p) + mon(q)))] * sign(p) * sign(q) for p in P for q in P
    )
    == 14400
)
print("The quadratic parity functional takes det(X)^2 to 14400.")

# Full rank-five ambient tensor with scalar one-mode marginals: use squared
# weights to avoid radicals. Matchings are checked on its entire support.
support = {(a, b, a ^ b, a, b): 1 for a, b in product((0, 1), repeat=2)}
support.update({(j,) * 5: 2 for j in (2, 3, 4)})
for k in range(5):
    assert [sum(w for e, w in support.items() if e[k] == j) for j in range(5)] == [
        2
    ] * 5
    assert len({e[:k] + e[k + 1 :] for e in support}) == len(support)
from itertools import combinations

assert not any(
    all(len({e[k] for e in candidate}) == 5 for k in range(5))
    for candidate in combinations(support, 5)
)
print("Rank-five example has all five marginals 2I and no rook placement.")
