"""Exact finite-field proof that D_3^2 is not in the full multihomogeneous ideal I_3."""

from itertools import permutations, product

p = 1000003
PERMS3 = list(permutations(range(3)))

MONS90 = [
    seq for seq in product(range(3), repeat=6) if seq.count(0) == 2 and seq.count(1) == 2 and seq.count(2) == 2
]
assert len(MONS90) == 90

PAIRS6 = [(0, 0), (0, 1), (0, 2), (1, 1), (1, 2), (2, 2)]
TARGET_MONS = []
mon_to_idx = {}


def enum_target(col, c0, c1, c2, cur):
    if col == 6:
        if c0 == 4 and c1 == 4 and c2 == 4:
            mon_to_idx[tuple(cur)] = len(TARGET_MONS)
            TARGET_MONS.append(tuple(cur))
        return
    rem = 2 * (6 - col)
    if c0 > 4 or c1 > 4 or c2 > 4 or (4 - c0) + (4 - c1) + (4 - c2) != rem:
        return
    for a, b in PAIRS6:
        nc0 = c0 + (a == 0) + (b == 0)
        nc1 = c1 + (a == 1) + (b == 1)
        nc2 = c2 + (a == 2) + (b == 2)
        if nc0 <= 4 and nc1 <= 4 and nc2 <= 4:
            cur.append((a, b))
            enum_target(col + 1, nc0, nc1, nc2, cur)
            cur.pop()


enum_target(0, 0, 0, 0, [])
assert len(TARGET_MONS) == 2385

DET_TERMS = [
    [(1, 2, 1), (2, 1, -1)],
    [(2, 0, 1), (0, 2, -1)],
    [(0, 1, 1), (1, 0, -1)],
]
mon90_to_idx = {m: i for i, m in enumerate(MONS90)}

F_polys = []
for s2 in PERMS3:
    for s3 in PERMS3:
        poly = {}
        for t0 in DET_TERMS[0]:
            for t1 in DET_TERMS[1]:
                for t2 in DET_TERMS[2]:
                    seq = [0] * 6
                    seq[s2[0]] = t0[0]
                    seq[3 + s3[0]] = t0[1]
                    seq[s2[1]] = t1[0]
                    seq[3 + s3[1]] = t1[1]
                    seq[s2[2]] = t2[0]
                    seq[3 + s3[2]] = t2[1]
                    tup = tuple(seq)
                    poly[tup] = poly.get(tup, 0) + t0[2] * t1[2] * t2[2]
        F_polys.append({k: v for k, v in poly.items() if v != 0})


def gauss_basis(vecs_dict):
    piv_row = {}
    piv_indices = []
    for idx, d in enumerate(vecs_dict):
        cur = {k: v % p for k, v in d.items() if v % p != 0}
        while cur:
            col = min(cur.keys())
            if col in piv_row:
                factor = cur[col]
                for c, val in piv_row[col].items():
                    nv = (cur.get(c, 0) - factor * val) % p
                    if nv == 0:
                        cur.pop(c, None)
                    else:
                        cur[c] = nv
            else:
                inv = pow(cur[col], p - 2, p)
                piv_row[col] = {c: (val * inv) % p for c, val in cur.items()}
                piv_indices.append(idx)
                break
    return piv_indices, piv_row


F_idx_dicts = [{mon90_to_idx[k]: v for k, v in poly.items()} for poly in F_polys]
piv_V3, _ = gauss_basis(F_idx_dicts)
assert len(piv_V3) == 33


def perm_sign(perm):
    return -1 if sum(1 for i in range(len(perm)) for j in range(i + 1, len(perm)) if perm[i] > perm[j]) % 2 else 1


detB2B3 = {}
for p2 in PERMS3:
    s2 = perm_sign(p2)
    for p3 in PERMS3:
        tup = tuple(list(p2) + list(p3))
        detB2B3[tup] = detB2B3.get(tup, 0) + s2 * perm_sign(p3)


def mul_mon90(m1, m2):
    return tuple((m1[i], m2[i]) if m1[i] <= m2[i] else (m2[i], m1[i]) for i in range(6))


target_poly = {}
for m1, c1 in detB2B3.items():
    for m2, c2 in detB2B3.items():
        idx = mon_to_idx[mul_mon90(m1, m2)]
        target_poly[idx] = (target_poly.get(idx, 0) + c1 * c2) % p
target_poly = {k: v for k, v in target_poly.items() if v != 0}
assert len(target_poly) == 441

piv_row = {}
rank = 0
for i in piv_V3:
    Fi = F_polys[i]
    for m in MONS90:
        cur = {}
        for m2, c2 in Fi.items():
            idx = mon_to_idx[mul_mon90(m, m2)]
            cur[idx] = (cur.get(idx, 0) + c2) % p
        cur = {k: v for k, v in cur.items() if v != 0}
        while cur:
            col = min(cur.keys())
            if col in piv_row:
                factor = cur[col]
                for c, val in piv_row[col].items():
                    nv = (cur.get(c, 0) - factor * val) % p
                    if nv == 0:
                        cur.pop(c, None)
                    else:
                        cur[c] = nv
            else:
                inv = pow(cur[col], p - 2, p)
                piv_row[col] = {c: (val * inv) % p for c, val in cur.items()}
                rank += 1
                break

assert rank == 1890
cur = dict(target_poly)
while cur:
    col = min(cur.keys())
    if col in piv_row:
        factor = cur[col]
        for c, val in piv_row[col].items():
            nv = (cur.get(c, 0) - factor * val) % p
            if nv == 0:
                cur.pop(c, None)
            else:
                cur[c] = nv
    else:
        break

assert len(cur) == 209
print(f"D_3^2 not in I_3 verified: dim(I_3 at multideg 2^6, row 4,4,4) = {rank}/{len(TARGET_MONS)}, remainder = {len(cur)} terms mod {p}.")
