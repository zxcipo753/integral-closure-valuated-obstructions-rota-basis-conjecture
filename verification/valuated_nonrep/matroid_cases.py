"""Finite Dress-Pluecker, ordinary matroid, and prescribed-subset checks."""
import argparse
import collections
import heapq
import itertools as it
import json
import random
from functools import lru_cache
from test_cover import Cover


def bits(s):
    return sum(1 << x for x in s)


def subsets(m,k):
    return [bits(a) for a in it.combinations(range(m),k)]


def members(mask):
    return [i for i in range(mask.bit_length()) if mask & (1 << i)]


def rank_from_bases(m, bases):
    return [max((x & b).bit_count() for b in bases) for x in range(1 << m)]


def dual(r):
    full = len(r)-1
    return [x.bit_count()+r[full^x]-r[full] for x in range(full+1)]


def principal(r, flat):
    # Adjoin a new point freely in the closure of the supplied nonempty set.
    return r + [min(r[x]+1,r[x|flat]) for x in range(len(r))]


def vamos():
    # Legs 0,1,2,3; the union of any two except 2 and 3 is a nonbasis.
    bad = {(3 << (2*i)) | (3 << (2*j)) for i,j in it.combinations(range(4),2)
           if (i,j) != (2,3)}
    return rank_from_bases(8, set(subsets(8,4))-bad)


def core(name):
    v = vamos()
    if name == "V8":
        return v
    pair = bits([0,1] if name == "leg" else [0,2])
    r = dual(principal(dual(v),pair))
    assert [r[x|256]-r[256] for x in range(256)] == v
    # Add a point on a second line through the coextended point. Deleting it
    # recovers the coextension, contracting element 8 then recovers V8.
    return principal(r,bits([8,4]))


def check_core(r):
    full = len(r)-1
    m = full.bit_length()
    n = r[full]
    for s in range(full+1):
        extra = members(full^s)
        for i in extra:
            assert r[s] <= r[s|1<<i] <= r[s]+1
        for i,j in it.combinations(extra,2):
            assert r[s|1<<i]+r[s|1<<j] >= r[s]+r[s|1<<i|1<<j]
    assert r[0] == 0
    conn = min(r[x]+r[full^x]-n for x in range(full+1) if 2<=x.bit_count()<=m-2)
    girth = min(x.bit_count() for x in range(1,full+1) if r[x]<x.bit_count())
    assert conn >= 2
    return dict(rank=n, points=m, min_connectivity=conn, girth=girth,
                bases=sum(x.bit_count()==n and r[x]==n for x in range(full+1)))


def height_vector(r, seed):
    m, n = (len(r)-1).bit_length(), r[-1]
    levels = subsets(m,n)
    if seed == 0:
        return {s:n-r[s] for s in levels}
    rng = random.Random(seed)
    weights = [[rng.choice([1,2,5,9,16,31,71]) for _ in range(m)] for _ in range(m)]
    height = {s:0 if r[s]==n else 10**8 for s in levels}
    queue = [(0,s) for s in levels if height[s]==0]
    heapq.heapify(queue)
    while queue:
        d,s = heapq.heappop(queue)
        if d != height[s]:
            continue
        for take in members(s):
            for add in members((len(r)-1)^s):
                prev = s ^ (1<<take) ^ (1<<add)
                nd = d+weights[add][take]
                if nd < height[prev]:
                    height[prev]=nd
                    heapq.heappush(queue,(nd,prev))
    return height


def check_plucker(v,m,n):
    count = 0
    for s in subsets(m,n-2):
        for a,b,c,d in it.combinations([1<<i for i in members((2**m-1)^s)],4):
            z = [v[s|a|b]+v[s|c|d],v[s|a|c]+v[s|b|d],v[s|a|d]+v[s|b|c]]
            assert z.count(min(z)) >= 2
            count += 1
    return count


def column_table(rows, val):
    n = len(rows)
    out = []
    for column in it.product(*rows):
        mask = 0
        for e in column:
            mask |= 1<<e
        out.append(val.get(mask,-1) if mask.bit_count()==n else -1)
    return out


def row_trials(name,seed,cover,count):
    r = core(name)
    info = check_core(r)
    m,n = info["points"],info["rank"]
    v = height_vector(r,seed)
    if seed >= 0:
        info["plucker_checks"] = check_plucker(v,m,n)
        assert all((v[s]==0)==(r[s]==n) for s in v)
    if seed < 0:
        v = {s:0 for s in subsets(m,n) if r[s]==n}
    rng = random.Random(9521+seed+{"V8":12,"cross":3501,"leg":1941}[name])
    good = [s for s in v if v[s]==0]
    bad = [s for s in v if v[s]>0]
    records = []
    for k in range(count):
        # Concentrate many configurations on shared points and on a
        # low-rank flat of the nonrepresentable core.
        anchor = rng.choice(good)
        pool = sorted(good,key=lambda s: (-(s&anchor).bit_count(),rng.random()))
        if k % 3:
            pool=pool[:max(7,len(pool)//6)]
        rows = [rng.choice(pool) for _ in range(n)]
        if seed >= 0:
            for i in range(1+k % n):
                if bad:
                    rows[i]=rng.choice(bad)
        rng.shuffle(rows)
        ordered = [members(s) for s in rows]
        costs = column_table(ordered,v)
        best,cols = cover.solve(n,costs)
        rec = dict(rows=rows,budget=sum(v[s] for s in rows),optimum=best,columns=cols)
        records.append(rec)
    return dict(core=name,seed=seed,info=info,heights=sorted(set(v.values())),trials=records)


@lru_cache(maxsize=None)
def schedules(n,k):
    choices = subsets(n,k)
    return [multiset for multiset in it.combinations_with_replacement(choices,n)
            if all(sum((a>>i)&1 for a in multiset)==k for i in range(n))]


def two_types(v,A,B,jsets):
    n=len(A)
    k=jsets[0].bit_count()
    complements=[members(s) for s in subsets(n,n-k)]
    options = []
    for jset in jsets:
        chosen_b = bits(B[i] for i in members(jset))
        step=[]
        for ix in complements:
            sb = chosen_b | bits(A[i] for i in ix)
            if sb in v:
                step.append((ix,v[sb]))
        options.append(step)
    @lru_cache(None)
    def dp(j, used):
        if j == n:
            return 0
        best = 10**9
        for ix,price in options[j]:
            if any(used[i]==n-k for i in ix):
                continue
            new = list(used)
            for i in ix:
                new[i] += 1
            best = min(best, price+dp(j+1,tuple(new)))
        return best
    return dp(0,(0,)*n)


def prescribed(name):
    r = core(name)
    m,n = (len(r)-1).bit_length(),r[-1]
    v=height_vector(r,908)
    check_plucker(v,m,n)
    good=[s for s,price in v.items() if price==0]
    bad=[s for s,price in v.items() if price>0]
    cases=[]
    for ix in range(4):
        A=(good if ix<=1 else bad)[ix]
        B=(good if ix==0 else bad)[-1-ix]
        for k in range(1,n):
            budget=(n-k)*v[A]+k*v[B]
            results=[two_types(v,members(A),members(B),s) for s in schedules(n,k)]
            cases.append(dict(A=A,B=B,k=k,budget=budget,instances=len(results),
                              max_optimum=max(results),min_optimum=min(results)))
    return cases


if __name__=="__main__":
    p=argparse.ArgumentParser()
    p.add_argument("mode",choices=["ordinary","valuated","prescribed"])
    p.add_argument("core",choices=["V8","leg","cross"])
    p.add_argument("--count",type=int,default=32)
    opts=p.parse_args()
    if opts.mode == "prescribed":
        result=prescribed(opts.core)
    else:
        seeds=[-1] if opts.mode=="ordinary" else [0,19,193]
        with Cover() as cover:
            result=[row_trials(opts.core,s,cover,opts.count) for s in seeds]
    print(json.dumps(result, separators=(",",":")))
