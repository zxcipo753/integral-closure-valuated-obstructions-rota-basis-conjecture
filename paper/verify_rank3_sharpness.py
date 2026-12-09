#!/usr/bin/env python3
"""Integer separating functional, rational ranks and a cubic evaluation minor."""
# SPDX-License-Identifier: MIT

from collections import Counter
from contextlib import redirect_stdout
from fractions import Fraction
from io import StringIO
from itertools import product
from math import gcd, prod
from pathlib import Path
from runpy import run_path

if not __debug__:
    raise RuntimeError("Run with assertions enabled.")

RANK3 = Path(__file__).resolve().parents[1] / "verification" / "rank3_cubic"


def coefficient_tables(filename):
    with redirect_stdout(StringIO()):
        return run_path(str(RANK3 / filename))


def canonical_graphs(monomial, permutations):
    """Quotient by coordinate permutations, column orders and matrix exchange."""
    def graphs(permutation):
        pairs = [tuple(sorted((permutation[i], permutation[j]))) for i, j in monomial]
        return tuple(sorted((tuple(sorted(pairs[:3])), tuple(sorted(pairs[3:])))))
    return min(graphs(p) for p in permutations)


def integer_pivot(row, echelon):
    while row:
        lead = min(row)
        if lead not in echelon:
            echelon[lead] = row
            return
        pivot = echelon[lead]
        common = gcd(row[lead], pivot[lead])
        a, b = pivot[lead] // common, row[lead] // common
        reduced = {i: a * v for i, v in row.items()}
        for i, v in pivot.items():
            reduced[i] = reduced.get(i, 0) - b * v
        content = gcd(*reduced.values())
        row = {i: v // content for i, v in reduced.items() if v}


def check_square():
    data = coefficient_tables("test_ideal_n3_full.py")
    permutations = data["PERMS3"]
    encode = data["mon_to_idx"]
    multiply = data["mul_mon90"]
    weights = {
        ("00 00 11", "11 22 22"): 4,
        ("00 00 11", "12 12 22"): 1,
        ("00 00 12", "11 12 22"): 2,
        ("00 01 12", "02 11 22"): 1,
        ("00 12 12", "01 01 22"): 2,
    }
    functional = []
    for monomial in data["TARGET_MONS"]:
        key = canonical_graphs(monomial, permutations)
        words = tuple(" ".join(f"{a}{b}" for a, b in graph) for graph in key)
        functional.append(weights.get(words, 0))
    echelon = {}
    for placement in data["F_polys"]:
        for m in data["MONS90"]:
            row = {encode[multiply(m, h)]: c for h, c in placement.items()}
            assert sum(functional[i] * c for i, c in row.items()) == 0
            integer_pivot(row, echelon)
    assert len(echelon) == 1890
    square = Counter()
    det = data["detB2B3"]
    for m, a in det.items():
        for h, b in det.items():
            square[encode[multiply(m, h)]] += a * b
    assert sum(functional[i] * c for i, c in square.items()) == 432
    integer_pivot({i: c for i, c in square.items() if c}, echelon)
    assert len(echelon) == 1891
    print("Square: integer separator 432; rational ranks 1890 and 1891.")


def signed_orbit(rep, actions):
    orbit = {}
    for permutation, sign in actions:
        word = tuple(sorted(permutation[i] for i in rep))
        assert orbit.setdefault(word, sign) == sign
    return orbit


def determinant_mod(rows, prime):
    matrix = [row[:] for row in rows]
    result = 1
    for i in range(len(rows)):
        j = next((j for j in range(i, len(rows)) if matrix[j][i] % prime), None)
        if j is None:
            return 0
        if j != i:
            matrix[i], matrix[j] = matrix[j], matrix[i]
            result = -result
        pivot = matrix[i][i] % prime
        result = result * pivot % prime
        for j in range(i + 1, len(rows)):
            c = matrix[j][i] * pow(pivot, -1, prime) % prime
            matrix[j] = [(x - c * y) % prime for x, y in zip(matrix[j], matrix[i])]
    return result


def check_cube():
    data = coefficient_tables("verify_exact_Q_and_ulb.py")
    permutations, det = data["PERMS3"], data["det3"]
    actions = [(action, prod(data["sgn"](p) for p in g))
               for action, g in zip(data["GROUP"], product(permutations, repeat=4))]
    # The integral syzygy S2 expresses the omitted first orbit in terms of these nine.
    reps = [(0, 0, 22), (0, 1, 12), (0, 1, 15), (0, 1, 18), (0, 1, 20),
            (0, 3, 19), (0, 3, 21), (0, 8, 15), (0, 8, 23)]
    orbits = [signed_orbit(rep, actions) for rep in reps]
    state = 2
    def entry():
        nonlocal state
        state = 16807 * state % (2**31 - 1)
        return state % 15 - 7

    rows = []
    for _ in range(10):
        x, y = [[[entry() for _ in range(3)] for _ in range(3)] for _ in range(2)]
        f = [prod(det(data["e"][j], x[a[j]], y[b[j]]) for j in range(3)) % 1009
             for a in permutations for b in permutations]
        row = [sum(s * f[i] * f[j] * f[k] for (i, j, k), s in orbit.items()) % 1009
               for orbit in orbits]
        rows.append(row + [(det(*x) * det(*y))**3 % 1009])
    assert determinant_mod(rows, 1009) == 882
    print("Cube: the ten-by-ten evaluation determinant is 882 modulo 1009.")
    q = Fraction(462176, 100000)
    assert q**3 - 6*q > 0 and (q**3 - 6*q)**2 > 5040
    assert 6 / q**2 > Fraction(28089, 100000)


if __name__ == "__main__":
    check_square()
    check_cube()
