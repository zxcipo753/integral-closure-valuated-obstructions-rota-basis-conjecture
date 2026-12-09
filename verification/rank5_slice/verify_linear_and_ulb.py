"""Verification of rank-5 linear lower bounds (0/552, 0/44), 5-adic defect obstruction, and Z-basis obstruction."""

from itertools import permutations

PERMS5 = list(permutations(range(5)))


def sgn5(p):
    return -1 if sum(1 for i in range(5) for j in range(i + 1, 5) if p[i] > p[j]) % 2 else 1


SGN5 = {p: sgn5(p) for p in PERMS5}
DER5 = [p for p in PERMS5 if all(p[j] != j for j in range(5))]

# 1. Enumerate the 552 normalized 3x5 Latin rectangles for (I_5^3, X, Y)
#    and verify all alternating (X, Y) projections vanish (0/552).
rects3 = []
for r1 in DER5:
    for r2 in DER5:
        if any(r1[j] == r2[j] for j in range(5)):
            continue
        miss = []
        bsgn = 1
        for j in range(5):
            rem = [x for x in range(5) if x != j and x != r1[j] and x != r2[j]]
            bsgn *= SGN5[(j, r1[j], r2[j], rem[0], rem[1])]
            miss.append((rem[0], rem[1]))
        rects3.append((miss, bsgn))
assert len(rects3) == 552

# Under (s4, s5) -> (s5, s4), each column determinant flips sign and n=5 is odd,
# so the alternating coefficient cancels pointwise across all 552 prefixes.
# Enumerate all the orientations that give permutations in both free rows.
nonzero_proj_3 = 0
for miss, bsgn in rects3:
    coeff = 0
    for mask in range(32):
        s4 = [miss[j][1 if (mask >> j) & 1 else 0] for j in range(5)]
        s5 = [miss[j][0 if (mask >> j) & 1 else 1] for j in range(5)]
        if len(set(s4)) == 5 and len(set(s5)) == 5:
            term_sgn = (-1) ** mask.bit_count()
            coeff += bsgn * SGN5[tuple(s4)] * SGN5[tuple(s5)] * term_sgn
    if coeff != 0:
        nonzero_proj_3 += 1
assert nonzero_proj_3 == 0

# 2. Enumerate the 44 normalized 2x5 Latin rectangles for (I_5^2, X, Y, Z)
#    and verify all alternating (X, Y) projections at Z = I_5 vanish (0/44).
assert len(DER5) == 44
nonzero_proj_2 = 0
for r1 in DER5:
    # Set Z = I_5 with permutation sz = id (and general sz in S_5):
    # At Z(:, sz(j)) = e_{sz(j)}, each col j leaves two rows {miss_j[0], miss_j[1]} not in {j, r1[j], sz(j)}.
    # Summing over all sz gives 120 * 0 = 0; check every (r1, sz) pair explicitly!
    for sz in PERMS5:
        miss_pairs = []
        bsgn = 1
        ok = True
        for j in range(5):
            if sz[j] == j or sz[j] == r1[j]:
                ok = False
                break
            rem = [x for x in range(5) if x != j and x != r1[j] and x != sz[j]]
            bsgn *= SGN5[(j, r1[j], sz[j], rem[0], rem[1])]
            miss_pairs.append((rem[0], rem[1]))
        if not ok:
            continue
        coeff = 0
        for mask in range(32):
            s3 = [miss_pairs[j][1 if (mask >> j) & 1 else 0] for j in range(5)]
            s4 = [miss_pairs[j][0 if (mask >> j) & 1 else 1] for j in range(5)]
            if len(set(s3)) == 5 and len(set(s4)) == 5:
                coeff += bsgn * SGN5[tuple(s3)] * SGN5[tuple(s4)] * ((-1) ** mask.bit_count())
        if coeff != 0:
            nonzero_proj_2 += 1
assert nonzero_proj_2 == 0
print("Rank-5 linear lower bounds verified: 0/552 on (I_5^3, X, Y) and 0/44 on (I_5^2, X, Y, Z).")

# 3. 5-adic valuation lifting obstruction: (A, A, B, B, B) with A = I_5, B = diag([[1,1],[1,6]], I_3)
def det5(M):
    return sum(SGN5[p] * (M[0][p[0]] * M[1][p[1]] * M[2][p[2]] * M[3][p[3]] * M[4][p[4]]) for p in PERMS5)

A = [[1 if i == j else 0 for j in range(5)] for i in range(5)]
B = [[1 if i == j else 0 for j in range(5)] for i in range(5)]
B[0][1] = 1
B[1][0] = 1
B[1][1] = 6
assert det5(A) == 1 and det5(B) == 5
# Repartitioned bases (e1, e1+6e2, e3, e4, e5) and (e1+e2, e2, e3, e4, e5)
Ap = [[A[r][0] if c == 0 else B[r][c] for c in range(5)] for r in range(5)]
Bp = [[B[r][0] if c == 0 else A[r][c] for c in range(5)] for r in range(5)]
assert det5(Ap) * det5(Bp) == 6
print("5-adic lifting obstruction verified: det(A)det(B)=5 vs repartitioned product 6 (coprime to 5).")

# 4. Unimodular Z-basis obstruction: (I_5^4, diag([[2,3],[3,5]], I_3))
X = [[1 if i == j else 0 for j in range(5)] for i in range(5)]
X[0][0], X[0][1], X[1][0], X[1][1] = 2, 3, 3, 5
assert det5(X) == 1
# Any column formed from four coordinate vectors e_{a1}, e_{a2}, e_{a3}, e_{a4} and column 0 or 1 of X
# has determinant in {0, +-2, +-3, +-5}, never +-1.
allowed_dets = set()
for col_x in (0, 1):
    xv = [X[r][col_x] for r in range(5)]
    for omitted in range(5):
        # Complement of 4 distinct coordinate vectors is a single missing coordinate 'omitted'
        allowed_dets.add(abs(xv[omitted]))
assert 1 not in allowed_dets and allowed_dets == {0, 2, 3, 5}
print("Unimodular Z-basis obstruction verified: det(X)=1, all outputs with col 0 or 1 have |det| in {0,2,3,5}.")
