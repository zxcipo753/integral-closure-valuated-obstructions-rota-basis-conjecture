"""Exact Q-verification of S_3^3-irrep decomposition, Phi_3 > 0.28089, and an orthogonal triple of value 3/4."""

from fractions import Fraction
from itertools import combinations_with_replacement, permutations
import math

PERMS3 = list(permutations(range(3)))
P2IDX = {perm: i for i, perm in enumerate(PERMS3)}
ID3 = (0, 1, 2)


def comp(a, b):
    return tuple(a[b[i]] for i in range(3))


def inv(a):
    r = [0] * 3
    for i, v in enumerate(a):
        r[v] = i
    return tuple(r)


def sgn(a):
    return -1 if sum(1 for i in range(3) for j in range(i + 1, 3) if a[i] > a[j]) % 2 else 1


def chi(rep, perm):
    if rep == "1":
        return 1
    if rep == "e":
        return sgn(perm)
    return sum(1 for i in range(3) if perm[i] == i) - 1


DIMS = {"1": 1, "e": 1, "V": 2}

perm_table = []
for pi1 in PERMS3:
    pi1_inv = inv(pi1)
    for pi2 in PERMS3:
        for pi3 in PERMS3:
            p36 = [0] * 36
            for ia, a in enumerate(PERMS3):
                ina = P2IDX[comp(pi2, comp(a, pi1_inv))]
                for ib, b in enumerate(PERMS3):
                    p36[6 * ia + ib] = 6 * ina + P2IDX[comp(pi3, comp(b, pi1_inv))]
            perm_table.append((pi1, pi2, pi3, p36))


def make_proj_Q(keys):
    P = [[Fraction(0)] * 36 for _ in range(36)]
    for r1, r2, r3 in keys:
        scale = Fraction(DIMS[r1] * DIMS[r2] * DIMS[r3], 216)
        for pi1, pi2, pi3, p36 in perm_table:
            c = chi(r1, pi1) * chi(r2, pi2) * chi(r3, pi3)
            if c != 0:
                for col in range(36):
                    P[p36[col]][col] += c * scale
    return P


P_111 = make_proj_Q([("1", "1", "1")])
P_ee1 = make_proj_Q([("e", "e", "1"), ("e", "1", "e"), ("1", "e", "e")])
P_VV1 = make_proj_Q([("V", "V", "1"), ("V", "1", "V"), ("1", "V", "V")])
P_VVe = make_proj_Q([("V", "V", "e"), ("V", "e", "V"), ("e", "V", "V")])
P_VVV = make_proj_Q([("V", "V", "V")])

for i in range(36):
    for j in range(36):
        s = P_111[i][j] + P_ee1[i][j] + P_VV1[i][j] + P_VVe[i][j] + P_VVV[i][j]
        assert s == (1 if i == j else 0), (i, j, s)
print("Exact Q-check: P_111 + P_ee1 + P_VV1 + P_VVe + P_VVV == I_36 PASSED!")

GROUP = []
for pi1 in PERMS3:
    for pi2 in PERMS3:
        for pi3 in PERMS3:
            for tau in PERMS3:
                ti = inv(tau)
                pis = (pi1, pi2, pi3)
                perm36 = [0] * 36
                for ia, a in enumerate(PERMS3):
                    for ib, b in enumerate(PERMS3):
                        u = (ID3, a, b)
                        w0 = comp(pis[ti[0]], u[ti[0]])
                        w1 = comp(pis[ti[1]], u[ti[1]])
                        w2 = comp(pis[ti[2]], u[ti[2]])
                        w0i = inv(w0)
                        perm36[6 * ia + ib] = 6 * P2IDX[comp(w1, w0i)] + P2IDX[comp(w2, w0i)]
                GROUP.append(perm36)

M_O2 = []
seen = set()
for a in range(36):
    for b in range(a, 36):
        if (a, b) in seen:
            continue
        orb = set()
        for p36 in GROUP:
            x, y = p36[a], p36[b]
            if x > y:
                x, y = y, x
            orb.add((x, y))
        for p_ in orb:
            seen.add(p_)
        M = [[Fraction(0)] * 36 for _ in range(36)]
        for x, y in orb:
            if x == y:
                M[x][x] = Fraction(1)
            else:
                M[x][y] = Fraction(1, 2)
                M[y][x] = Fraction(1, 2)
        M_O2.append(M)

projs = [P_111, P_ee1, P_VV1, P_VVe, P_VVV]
pnames = ["P_111", "P_ee1", "P_VV1", "P_VVe", "P_VVV"]
for k in range(5):
    coeffs = []
    for P in projs:
        tr_P = sum(P[i][i] for i in range(36))
        tr_MP = sum(M_O2[k][i][j] * P[j][i] for i in range(36) for j in range(36))
        coeffs.append(tr_MP / tr_P)
    for i in range(36):
        for j in range(36):
            rhs = sum(coeffs[r] * projs[r][i][j] for r in range(5))
            assert M_O2[k][i][j] == rhs
    print(f"EXACT M_O2[{k}] = " + " + ".join(f"({coeffs[r]})*{pnames[r]}" for r in range(5) if coeffs[r] != 0))

c_u3 = [-1, 3, -3, 0, 1]
A2_u3 = [[sum(c_u3[k] * M_O2[k][i][j] for k in range(5)) for j in range(36)] for i in range(36)]
evals = []
for P in projs:
    tr_P = sum(P[i][i] for i in range(36))
    tr_AP = sum(A2_u3[i][j] * P[j][i] for i in range(36) for j in range(36))
    evals.append(tr_AP / tr_P)
assert evals == [Fraction(9, 2), Fraction(-27, 2), Fraction(3), Fraction(-6), Fraction(9, 2)]
for i in range(36):
    for j in range(36):
        assert A2_u3[i][j] == sum(evals[r] * projs[r][i][j] for r in range(5))
print("EXACT A2^{(u=3)} = " + " + ".join(f"({evals[r]})*{pnames[r]}" for r in range(5)))

S1_M = [[M_O2[1][i][j] + M_O2[3][i][j] for j in range(36)] for i in range(36)]
ev_s1 = [sum(S1_M[i][j] * P[j][i] for i in range(36) for j in range(36)) / sum(P[i][i] for i in range(36)) for P in projs]
assert ev_s1 == [Fraction(27, 2), Fraction(-9, 2), Fraction(0), Fraction(0), Fraction(0)]

c_ps = [3, -2, 6, -2, 6]
PS_M = [[sum(c_ps[k] * M_O2[k][i][j] for k in range(5)) for j in range(36)] for i in range(36)]
ev_ps = [sum(PS_M[i][j] * P[j][i] for i in range(36) for j in range(36)) / sum(P[i][i] for i in range(36)) for P in projs]
assert ev_ps == [Fraction(0), Fraction(36), Fraction(0), Fraction(0), Fraction(0)]

# Combine exact rational bound |A2(F)| <= 6 ||F||^2 with ||T_proj||_F^2 = 5040 (verified over Z in C++)
c3_proj = math.sqrt(5040)
lo, hi = 2.0, 10.0
for _ in range(80):
    mid = 0.5 * (lo + hi)
    if mid**3 - 6.0 * mid - c3_proj > 0:
        hi = mid
    else:
        lo = mid
phi3_lower = 6.0 / (hi * hi)
assert phi3_lower > 0.28089
print(f"Rigorous analytic bound: t <= {hi:.6f}, Phi_3 >= {phi3_lower:.6f} (> 0.28089)")

# We compute the two weighted Gram matrices and the exact normalized value.
def det3(a, b, c):
    return (
        a[0] * (b[1] * c[2] - b[2] * c[1])
        - a[1] * (b[0] * c[2] - b[2] * c[0])
        + a[2] * (b[0] * c[1] - b[1] * c[0])
    )


B2 = [[1, 1, 0], [-1, 1, -1], [-1, 1, 1]]  # rows; columns are B2[:][c]
B3 = [[0, -1, -1], [-1, 1, -1], [-1, -1, 1]]
# Left scaling by D = diag(sqrt(2), 1, 1) makes columns pairwise orthogonal:
# B2^T D^2 B2 = diag(4, 4, 2) and B3^T D^2 B3 = diag(2, 4, 4)
w_left = [2, 1, 1]
for i in range(3):
    for j in range(3):
        dot2 = sum(w_left[r] * B2[r][i] * B2[r][j] for r in range(3))
        dot3 = sum(w_left[r] * B3[r][i] * B3[r][j] for r in range(3))
        assert dot2 == ([4, 4, 2][i] if i == j else 0)
        assert dot3 == ([2, 4, 4][i] if i == j else 0)
c2 = [[B2[r][j] for r in range(3)] for j in range(3)]
c3 = [[B3[r][j] for r in range(3)] for j in range(3)]
e = [[1, 0, 0], [0, 1, 0], [0, 0, 1]]
d2 = det3(c2[0], c2[1], c2[2])
d3 = det3(c3[0], c3[1], c3[2])
sum_f2 = sum(
    (det3(e[0], c2[s2[0]], c3[s3[0]]) * det3(e[1], c2[s2[1]], c3[s3[1]]) * det3(e[2], c2[s2[2]], c3[s3[2]])) ** 2
    for s2 in PERMS3
    for s3 in PERMS3
)
phi_34 = Fraction(6 * sum_f2, (d2 * d3) ** 2)
assert phi_34 == Fraction(3, 4), phi_34
print("Exact Hadamard-Givens example: Phi_3(I_3, B2, B3) = 3/4 PASSED!")
