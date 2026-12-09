"""Rank-five polynomial determinants over Q or Q(zeta_5), with exact t-orders.

Each scalar maps (t-degree, exponent of zeta_5) to an integer coefficient.
The two integer packing bases used below have proved coefficient bounds.
"""
import argparse
import itertools as it
import json
import math
import random
from functools import lru_cache
from test_cover import Cover


def put(vector, coordinate, degree, power, coefficient):
    scalar = vector[coordinate]
    key = degree, power % 5
    scalar[key] = scalar.get(key, 0) + coefficient
    if scalar[key] == 0:
        del scalar[key]


def blank():
    return [[{} for _ in range(5)] for _ in range(25)]


def parity_instance():
    out = blank()
    pairs = [[(0,1), (2,3)], [(0,2), (1,3)], [(0,3), (1,2)]]
    for u, v in enumerate(out):
        row, slot = divmod(u, 5)
        if row < 3:
            a, b = pairs[row][slot == 0]
            if a < 3:
                put(v, a, 0, 0, 1)
            if b < 3:
                put(v, b, 0, 0, -1)
        else:
            put(v, row, 0, 0, 1)
        # Highest degree term on each input row is an identity matrix.
        put(v, slot, 2, 0, 1)
        if (row, slot) == (0, 0):
            put(v, 0, 1, 0, 1)
    return out


def flat_instance(rank, seed):
    rng = random.Random(seed)
    out = blank()
    for u, v in enumerate(out):
        row, slot = divmod(u, 5)
        a = (slot + row*row) % rank
        put(v, a, 0, 0, rng.choice([-1,1]))
        # Opposite and repeated directions in the quotient, followed by a
        # second correction inside a different coordinate subspace.
        b = rank + (slot//2 + row % 3) % (5-rank)
        put(v, b, 1+(row+slot)%2, 0, rng.choice([-1,1]))
        for _ in range(2):
            put(v, rng.randrange(5), rng.choice([2,3,4]), 0, rng.choice([-1,1]))
        put(v, slot, 6, 0, 1)
    return out


def fourier_instance(seed, common):
    rng = random.Random(seed)
    out = blank()
    for row in range(5):
        levels = [0,0,1,2,4] if common else rng.choice(
            [[0,0,1,2,4], [1,0,0,2,4], [0,1,2,0,3], [0,0,2,4,1]])
        order = list(range(5))
        rng.shuffle(order)
        shift = rng.randrange(5)
        for slot in range(5):
            for i in range(5):
                for k in range(5):
                    # Fourier eigenvectors with cyclic phase shifts. Within
                    # each row this factors as F diag(t^levels) D P F.
                    power = i*k + k*shift + order[k]*slot
                    put(out[5*row+slot], i, levels[k], power, 1)
    return out


@lru_cache(maxsize=None)
def wedge_steps(k):
    old = list(it.combinations(range(5), k-1))
    steps = []
    for coords in it.combinations(range(5), k):
        steps.append([(old.index(coords[:j]+coords[j+1:]), c,
                       (-1)**(k-1-j)) for j,c in enumerate(coords)])
    return steps


def wedge(prefix, v, k):
    return tuple(sum(sign * prefix[pos] * v[c] for pos,c,sign in terms)
                 for terms in wedge_steps(k))


class PackedDeterminants:
    def __init__(self, vectors):
        height = max(sum(map(abs, scalar.values())) for v in vectors for scalar in v)
        maxdegree = max(d for v in vectors for scalar in v for d,_ in scalar)
        bound = math.factorial(5) * height**5
        self.k = bound.bit_length()+1
        self.has_root = any(s for v in vectors for entry in v for _,s in entry)
        self.s = 5*maxdegree*self.k + bound.bit_length()+2
        self.mask = (1<<self.s)-1
        self.half = 1<<(self.s-1)
        self.vectors = [tuple(sum(a << (d*self.k + s*self.s) for (d,s),a in entry.items())
                              for entry in v) for v in vectors]

    def order(self, packed):
        if self.has_root:
            cyclic = [0]*5
            i = 0
            while packed:
                digit = packed & self.mask
                if digit >= self.half:
                    digit -= self.mask+1
                cyclic[i % 5] += digit
                packed = (packed-digit) >> self.s
                i += 1
            assert i <= 21
            entries = [x-cyclic[4] for x in cyclic[:4]]
        else:
            entries = [packed]
        return min((((x & -x).bit_length()-1)//self.k for x in entries if x), default=-1)

    def cost(self, indices):
        prefix = (1,)
        for k,index in enumerate(indices, 1):
            prefix = wedge(prefix, self.vectors[index], k)
        return self.order(prefix[0])

    def tables(self):
        rows = [self.cost(range(start,start+5)) for start in range(0,25,5)]
        assert min(rows) >= 0
        prefixes = [(1,)]
        for row in range(5):
            prefixes = [wedge(p,v,row+1) for p in prefixes for v in self.vectors[5*row:5*row+5]]
        return rows, [self.order(p[0]) for p in prefixes]


def run(cases):
    records = []
    with Cover() as cover:
        for name, vectors in cases:
            calc = PackedDeterminants(vectors)
            rows, costs = calc.tables()
            best, cols = cover.solve(5, costs)
            # Re-evaluate each witness directly, without the prefix tree.
            digits = list(it.product(range(5), repeat=5))
            for col in cols:
                assert costs[col] == calc.cost([5*i+j for i,j in enumerate(digits[col])])
            rec = dict(name=name, row_costs=rows, budget=sum(rows), optimum=best,
                       finite_columns=sum(c >= 0 for c in costs),
                       zero_columns=costs.count(0), columns=cols)
            if name == "K4-parity":
                assert rows == [6,6,10,8,8]
                assert best == 1 and costs[0] == 1
                assert all(costs[sum(s*5**i for i in range(5))] == 0 for s in range(1,5))
            if name.startswith("Fourier"):
                # F and the two phase/permutation factors are units in t.
                assert all(r in (6,7) for r in rows)
            records.append(rec)
    return records


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("family", choices=["flat","fourier","parity"])
    args = parser.parse_args()
    if args.family == "flat":
        cases = [(f"flat-{r}-{s}",flat_instance(r,s)) for r in (1,2,3) for s in (7,19,101,333)]
    elif args.family == "fourier":
        cases = [(f"Fourier-{'common' if c else 'mixed'}-{s}",fourier_instance(s,c))
                 for c in (True,False) for s in (13,101,229)]
    else:
        cases = [("K4-parity",parity_instance())]
    results = run(cases)
    print(json.dumps(results, indent=2))
