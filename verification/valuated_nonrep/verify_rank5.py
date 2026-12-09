"""Run the 21 disjoint rank-five blocks; check their counts independently."""
import argparse
import itertools as it
import json
import math
import os
from pathlib import Path
import subprocess
import tempfile
from matroid_cases import check_core, dual, principal, vamos


def split_relations(supports,oracle):
    labels=[15,195,204,307,316]
    coeff={s:tuple(int((s&h)==h) for h in labels) for s in supports}
    assert all(sum(coeff[s])==int(oracle[s]<5) for s in supports)
    total=0
    tripods=0
    for A in it.combinations(range(9),3):
        t=sum(1<<i for i in A)
        for a,b,c,d in it.combinations([1<<i for i in range(9) if i not in A],4):
            pairs=[(t|a|b,t|c|d),(t|a|c,t|b|d),(t|a|d,t|b|c)]
            vals=[tuple(x+y for x,y in zip(coeff[s],coeff[u])) for s,u in pairs]
            universal=any(vals.count(v)>=2 and all(all(x<=y for x,y in zip(v,w)) for w in vals)
                          for v in vals)
            if not universal:
                assert set(vals)=={(1,0,0,0,0),(0,1,0,0,0),(0,0,1,0,0)}
                tripods+=1
            total+=1
    assert (total,tripods)==(1260,24)
    return dict(total=total,require_minimum_twice=tripods)


def orbit_count(supports):
    # Burnside, independently of the C++ combinadic indexing. A fixed row
    # multiset assigns a common multiplicity to all members of each cycle.
    fixed=0
    for perms in it.permutations([4,5,8]):
        for flips in it.product((0,1),repeat=3):
            for swap in (0,1):
                dest=dict(zip([4,5,8],perms))
                for i,start in enumerate([0,2,6]):
                    new=(start^2) if swap and start<4 else start
                    dest[start],dest[start+1]=new+flips[i],new+1-flips[i]
                act={s:sum(1<<dest[e] for e in range(9) if s & (1<<e)) for s in supports}
                assert set(act.values())==set(supports)
                unseen=set(supports)
                series=[1,0,0,0,0,0]
                while unseen:
                    first=unseen.pop()
                    x=act[first]
                    length=1
                    while x!=first:
                        unseen.remove(x)
                        length+=1
                        x=act[x]
                    for j in range(length,6):
                        series[j]+=series[j-length]
                fixed+=series[5]
    assert fixed%96==0
    return fixed//96


if __name__=="__main__":
    parser=argparse.ArgumentParser()
    parser.add_argument("--grouped",action="store_true")
    args=parser.parse_args()
    oracle=dual(principal(dual(vamos()),48))
    info=check_core(oracle)
    assert info==dict(rank=5,points=9,min_connectivity=2,girth=4,bases=109)
    assert [oracle[x|256]-oracle[256] for x in range(256)]==vamos()
    supports=[s for s in range(512) if s.bit_count()==5 and (args.grouped or oracle[s]==5)]
    sizes=range(4) if args.grouped else (1,2,3)
    classes=[sum((s&304).bit_count()==i for s in supports) for i in sizes]
    assert classes==([6,45,60,15] if args.grouped else [36,60,13])
    checks=split_relations(supports,oracle) if args.grouped else None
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
        for ct in it.product(range(6),repeat=len(classes)):
            if sum(ct)!=5: continue
            extra=["cones"] if args.grouped else []
            proc=subprocess.run([str(prog),*extra,*map(str,ct)],capture_output=True,
                                text=True,timeout=25)
            if proc.returncode:
                raise RuntimeError(f"{ct}: {proc.stderr}")
            *pattern,total,reps=map(int,proc.stdout.split())
            assert tuple(pattern)==ct and 1<=reps<=total
            assert total==math.prod(math.comb(k+a-1,a) for k,a in zip(classes,ct))
            blocks.append(dict(rows=ct,multisets=total,representatives=reps))
    finally:
        if tmpdir is not None:
            tmpdir.cleanup()
    total=sum(x['multisets'] for x in blocks)
    reps=sum(x['representatives'] for x in blocks)
    assert total==math.comb(len(supports)+4,5)
    assert reps==orbit_count(supports)
    print(json.dumps(dict(core=info,blocks=blocks,multisets=total,representatives=reps,
                          symbolic_plucker_checks=checks),
                     indent=2))
