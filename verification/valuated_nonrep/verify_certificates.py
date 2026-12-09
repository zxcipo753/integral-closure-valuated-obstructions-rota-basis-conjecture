"""Independent witness/orbit checker and small exact algebraic checks."""
import itertools as it
import math
from collections import Counter
from fractions import Fraction
from pathlib import Path
import random


def check_vamos(path):
    exceptions = {15,51,195,60,204}
    rows = [s for s in range(256) if s.bit_count()==4]
    permutations = []
    for flip in it.product((0,1),repeat=4):
        for ab,cd in it.product((False,True),repeat=2):
            legs = ((1,0) if ab else (0,1))+((3,2) if cd else (2,3))
            table = {}
            for s in rows:
                table[s] = sum(1<<(2*legs[e//2]+((e%2)^flip[e//2]))
                               for e in range(8) if s & (1<<e))
            assert {table[s] for s in exceptions} == exceptions
            permutations.append(table)
    seen=set()
    count=0
    with path.open() as stream:
        for line in stream:
            a,b,c,d,*cols = list(map(int,line.split()))
            row=(a,b,c,d)
            assert len(cols)==4 and row==tuple(sorted(row)) and set(row)<=set(rows)
            tables = [[e for e in range(8) if s&(1<<e)] for s in row]
            slots=[[(col//4**(3-i))%4 for i in range(4)] for col in cols]
            assert all(sorted(x)==list(range(4)) for x in zip(*slots))
            out=[]
            for slot in slots:
                elements={tab[a] for tab,a in zip(tables,slot)}
                assert len(elements)==4
                out.append(sum(1<<e for e in elements))
            assert all(out.count(h)<=row.count(h) for h in exceptions)
            orbit={tuple(sorted((p[a],p[b],p[c],p[d]))) for p in permutations}
            representative=min(orbit)
            assert representative not in seen
            seen.add(representative)
            count+=len(orbit)
    assert count==math.comb(73,4)==1088430
    print(f"V8: {len(seen)} distinct certified orbits, {count} input multisets")


def even(p):
    return sum(a>b for i,a in enumerate(p) for b in p[i+1:])%2==0


def cycle(n, word):
    p=list(range(n))
    for a,b in zip(word,word[1:]+word[:1]):
        p[a]=b
    return tuple(p)


def composition(p,q):
    return tuple(p[j] for j in q)


def quartic(n, seed):
    rng=random.Random(seed)
    mat=[[rng.randrange(-4,5) for _ in range(n)] for _ in range(n)]
    perms=list(it.permutations(range(n)))
    m={p:math.prod(mat[i][p[i]] for i in range(n)) for p in perms}
    alt=[p for p in perms if even(p)]
    mean=lambda xs: Fraction(sum(xs),len(alt))
    a=mean(m[p] for p in alt)
    b=mean(m[p] for p in perms if not even(p))
    eta={p:m[p]-(a if even(p) else b) for p in perms}
    identity=tuple(range(n))
    u=cycle(n,(0,1))
    v=cycle(n,(2,3))
    orientation=cycle(n,(0,1,2))
    reverse=cycle(n,(0,2,1))
    e_pair=[identity,composition(u,v)]
    o_pair=[u,v]
    e_triple=[identity,orientation,reverse]
    o_triple=[u,cycle(n,(1,2)),cycle(n,(0,2))]
    def moment(family,degree):
        return mean(sum(math.prod(eta[composition(g,p)] for p in subset)
                        for subset in it.combinations(family,degree)) for g in alt)
    Q=moment(o_pair,2)-moment(e_pair,2)
    E,O=moment(e_triple,2),moment(o_triple,2)
    C=moment(o_triple,3)-moment(e_triple,3)
    z=a-b
    assert Q==a*a-b*b
    assert a**3-b**3==b*O-a*E+C
    assert z**4+2*(O+E)*z*z-4*C*z+3*Q*Q-2*Q*(O-E)==0
    return z!=0


def check_packed_samples():
    # Independent sparse-polynomial Leibniz expansion modulo z^5 - 1;
    # the final difference from the fifth coefficient imposes Phi_5.
    from polynomial_cases import PackedDeterminants, flat_instance, fourier_instance, parity_instance
    def unpacked_order(columns):
        total=Counter()
        for perm in it.permutations(range(5)):
            term={(0,0):(1 if even(perm) else -1)}
            for c,row in enumerate(perm):
                new=Counter()
                for (d1,z1),v in term.items():
                    for (d2,z2),w in columns[c][row].items():
                        new[d1+d2,(z1+z2)%5]+=v*w
                term=new
            total.update(term)
        for degree in sorted({d for d,z in total}):
            if any(total[degree,z]!=total[degree,4] for z in range(4)):
                return degree
        return -1
    selections=[[0,5,10,15,20],[4,9,14,19,24],[0,7,14,16,22],[2,7,12,17,22],
                list(range(5)),list(range(15,20))]
    count=0
    for vec in [parity_instance(),flat_instance(2,19),fourier_instance(13,True),
                fourier_instance(101,False)]:
        packed=PackedDeterminants(vec)
        for ix in selections:
            assert packed.cost(ix)==unpacked_order([vec[e] for e in ix])
            count+=1
    print(f"{count} determinant orders also checked by unpacked polynomial expansion")


if __name__=="__main__":
    check_vamos(Path(__file__).with_name("vamos_witnesses.txt"))
    checks=[quartic(n,seed) for n,seeds in [(5,range(5)),(7,range(2))] for seed in seeds]
    assert all(checks)
    print("Centered quartic checked on seven nonsingular integer matrices of orders five and seven")
    check_packed_samples()
