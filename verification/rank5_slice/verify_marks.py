"""Compute Ercan's quartic from all order-five Latin squares, over the integers."""

from collections import Counter
from fractions import Fraction
from itertools import combinations_with_replacement, permutations

perms = list(permutations(range(5)))
unit = perms[0]


def sign(p):
    return (-1) ** sum(a > b for i, a in enumerate(p) for b in p[i + 1 :])


signs = {p: sign(p) for p in perms}
terms = Counter()
normalized_count = 0


def visit(rows, used):
    global normalized_count
    if len(rows) == 5:
        normalized_count += 1
        coefficient = 1
        for row in rows:
            coefficient *= signs[row]
        for col in zip(*rows):
            coefficient *= signs[col]
        diagonal = [rows[i][i] for i in range(4)]
        for relabel in perms:
            terms[tuple(sorted(relabel[j] for j in diagonal))] += coefficient
        return
    for p in perms:
        if not any(used[j] & (1 << v) for j, v in enumerate(p)):
            visit(rows + [p], [used[j] | (1 << v) for j, v in enumerate(p)])


visit([unit], [1 << j for j in unit])
assert normalized_count == 1344


def product(values):
    res = 1
    for a in values:
        res *= a
    return res


def eval_terms(z):
    return sum(c * product(z[j] for j in key) for key, c in terms.items())


two = eval_terms((1, -1, 0, 0, 0))
four = eval_terms((1, 1, -1, -1, 0))
beta = Fraction(four - 2 * two, 8)
alpha = Fraction(two - 4 * beta, 2)
print("tr(Z0^4) coefficient", alpha, "; tr(Z0^2)^2 coefficient", beta)

# Coefficient comparison of homogeneous diagonal quartics by polarization.
for v in combinations_with_replacement(range(5), 4):
    zs = [[Fraction(int(i == j)) - Fraction(1, 5) for j in range(5)] for i in v]
    quartic = sum(product(z[j] for z in zs) for j in range(5))
    dot = lambda a, b: sum(x * y for x, y in zip(a, b))
    paired = (
        sum(
            dot(zs[0], zs[i]) * dot(zs[j], zs[k])
            for i, j, k in [(1, 2, 3), (2, 1, 3), (3, 1, 2)]
        )
        / 3
    )
    multiplicity = len(set(permutations(v)))
    assert multiplicity * (alpha * quartic + beta * paired) == terms[v]
print("All 70 coefficients of the diagonal quartic verified.")


# Direct arithmetic over Q[t]/(t^2+3t+1): a+b*t is (a,b).
def add(x, y):
    return x[0] + y[0], x[1] + y[1]


def multiply(x, y):
    a, b = x
    c, d = y
    return a * c - b * d, a * d + b * c - 3 * b * d


one = (1, 0)
zero = (0, 0)
t = (0, 1)
reciprocal = (-3, -1)
assert multiply(t, reciprocal) == one
matrix = [[t if i == j else one for j in range(5)] for i in range(5)]
recip = [[reciprocal if i == j else one for j in range(5)] for i in range(5)]
for i in range(5):
    for j in range(5):
        s = zero
        for k in range(5):
            s = add(s, multiply(matrix[i][k], recip[j][k]))
        assert s == ((5, 0) if i == j else zero)
        assert multiply(matrix[i][j], recip[i][j]) == one
print("Real inverse-orthogonal example verified exactly in Q(sqrt(5)).")
