"""A nonprincipal extension giving both a Vamos and an M(K4) minor."""
import itertools as it
import json
import math
import os
from pathlib import Path
import subprocess
import tempfile
from matroid_cases import bits, check_core, dual, members, subsets, vamos


def modular_extension(r, seeds):
    m=(len(r)-1).bit_length()
    closure=[s|bits(e for e in range(m) if r[s|1<<e]==r[s]) for s in range(1<<m)]
    flats=sorted(set(closure))
    cut={f for f in flats if any((x&f)==x for x in seeds)}
    while True:
        forced={s&t for s,t in it.combinations(cut,2) if r[s]+r[t]==r[s&t]+r[s|t]}
        add={f for f in flats if any((f&x)==x for x in forced)}
        if add<=cut:
            break
        cut|=add
    return r+[r[s]+int(closure[s] not in cut) for s in range(1<<m)]


def graphic_minor(r):
    m=(len(r)-1).bit_length()
    for contracted in subsets(m,r[-1]-3):
        if r[contracted]!=r[-1]-3: continue
        rank=lambda s:r[s|contracted]-r[contracted]
        for els in it.combinations(members((len(r)-1)^contracted),6):
            if rank(bits(els))!=3 or any(rank(bits(pair))<2 for pair in it.combinations(els,2)):
                continue
            tri=[bits(t) for t in it.combinations(els,3) if rank(bits(t))==2]
            if (len(tri)==4 and all((s&t).bit_count()==1 for s,t in it.combinations(tri,2))
                    and all(sum((s>>e)&1 for s in tri)==2 for e in els)):
                return contracted,bits(els),tri
    return None


def full_sectors(r):
    circuit=15
    isolated=[s for s in subsets(9,5) if r[s]<5 and (s&circuit)!=circuit]
    assert set(isolated)=={307,451,229,234,316,460}
    special=[circuit|(1<<i) for i in range(4,9)]
    total=0
    for high in special:
        labels=[circuit,high,*isolated]
        weights={s:tuple(int((s&h)==h) for h in labels) for s in subsets(9,5)}
        for a in it.combinations(range(9),3):
            b=bits(a)
            for x,y,z,w in it.combinations([1<<i for i in range(9) if i not in a],4):
                pairs=[(b|x|y,b|z|w),(b|x|z,b|y|w),(b|x|w,b|y|z)]
                vals=[tuple(i+j for i,j in zip(weights[p],weights[q])) for p,q in pairs]
                assert any(vals.count(v)>=2 and all(all(i<=j for i,j in zip(v,w)) for w in vals)
                           for v in vals)
                total+=1
    # For any three outside points the complementary bases in the
    # corresponding relation on {0,1,2} have exactly three circuit elements.
    for tri in it.combinations(range(4,9),3):
        for a,b in it.combinations(tri,2):
            assert r[7|(1<<a)|(1<<b)]==5
    return total


def orbit_count(rows):
    fixed=0
    for twist in range(4):
        for flip in (0,1):
            g=[e^twist for e in range(4)]+[4,5,6^flip,7^flip,8]
            act={s:bits(g[e] for e in members(s)) for s in rows}
            assert set(act.values())==set(rows) and all(act[act[s]]==s for s in rows)
            n1=sum(act[s]==s for s in rows)
            n2=(len(rows)-n1)//2
            for pairs in (0,1,2):
                singles=5-2*pairs
                a=math.comb(n1+singles-1,singles) if n1 or not singles else 0
                b=math.comb(n2+pairs-1,pairs) if n2 else int(pairs==0)
                fixed+=a*b
    assert fixed%8==0
    return fixed//8


if __name__=="__main__":
    r=dual(modular_extension(dual(vamos()),(21,26,240)))
    info=check_core(r)
    assert info==dict(rank=5,points=9,min_connectivity=2,girth=4,bases=115)
    assert [r[s|256]-r[256] for s in range(256)]==vamos()
    minor=graphic_minor(r)
    assert minor==(192,303,[259,37,42,268])
    def minor_basis(s):
        return s.bit_count()==3 and r[s|192]-r[192]==3
    left,right=bits([0,1,2]),bits([3,5,8])
    for e in (1,2):
        assert [f for f in members(right)
                if minor_basis(left^(1<<e)^(1<<f)) and minor_basis(right^(1<<e)^(1<<f))]==[3]
    checks=full_sectors(r)
    env_dir = os.environ.get("ROTA_BIN_DIR")
    tmpdir = None
    if env_dir and (Path(env_dir) / "rank5_core").exists():
        prog = (Path(env_dir) / "rank5_core").resolve()
    elif Path(__file__).with_name("rank5_core").exists():
        prog = Path(__file__).with_name("rank5_core").resolve()
    else:
        tmpdir = tempfile.TemporaryDirectory()
        prog = Path(tmpdir.name) / "rank5_core"
        subprocess.run(
            [os.environ.get("CXX", "c++"), "-O3", "-std=c++17", str(Path(__file__).with_name("rank5_core.cpp")), "-o", str(prog)],
            check=True,
        )
    try:
        blocks=[]
        sizes=[6,45,60,15]
        for pattern in it.combinations_with_replacement(range(4),5):
            c=[pattern.count(i) for i in range(4)]
            result=subprocess.run([str(prog),"mixedfull",*map(str,c)],
                                  capture_output=True,text=True,timeout=25)
            if result.returncode:
                raise RuntimeError(f"{c}: {result.stderr}")
            *out,t,k,extra=map(int,result.stdout.split())
            assert out==c and t==math.prod(math.comb(a+b-1,b) for a,b in zip(sizes,c))
            blocks.append(dict(counts=c,multisets=t,reps=k,additional_witnesses=extra))
    finally:
        if tmpdir is not None:
            tmpdir.cleanup()
    total=sum(b["multisets"] for b in blocks)
    reps=sum(b["reps"] for b in blocks)
    extra=sum(b["additional_witnesses"] for b in blocks)
    assert total==math.comb(130,5) and reps==orbit_count(subsets(9,5))
    print(json.dumps(dict(core=info,graphic_minor=minor,plucker_checks=checks,
                          multisets=total,ordinary_subfamily=math.comb(119,5),
                          representatives=reps,additional_witnesses=extra,blocks=blocks),indent=2))
