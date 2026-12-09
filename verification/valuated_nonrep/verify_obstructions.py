"""Exact checks of the positive-cost gap and two invalid height models."""
from collections import Counter
import itertools as it
from matroid_cases import column_table, dual, members, principal, subsets, vamos
from polynomial_cases import PackedDeterminants, parity_instance
from test_cover import Cover


def binary_fractional_cover(costs):
    stars=[(0,0,0)]*7+[(0,1,1),(1,0,1),(1,1,0)]
    indices=[[0 for _ in range(5)] for _ in stars]
    for row in range(3):
        zeros=it.cycle(range(1,5))
        for j,word in enumerate(stars):
            indices[j][row]=0 if word[row] else next(zeros)
    for j,row in enumerate(indices):
        row[3]=row[4]=j%5
    assert all(Counter(x)==dict.fromkeys(range(5),2) for x in zip(*indices))
    for s in indices:
        col=sum(slot*5**(4-i) for i,slot in enumerate(s))
        assert costs[col]==0


def main():
    rows,table=PackedDeterminants(parity_instance()).tables()
    binary_fractional_cover(table)
    with Cover() as solver:
        assert sum(rows)==38 and solver.solve(5,table)[0]==1
        r=dual(principal(dual(vamos()),48))
        allsets=subsets(9,5)
        raw={s:(0 if r[s]==5 else 1 if s==31 else 2) for s in allsets}
        assert [raw[x]+raw[y] for x,y in [(31,295),(47,279),(271,55)]]==[1,2,2]
        inputs=[31]+[295]*4
        assert sum(raw[s] for s in inputs)==1
        assert solver.solve(5,column_table(list(map(members,inputs)),raw))[0]==2
        weights=[1,2,2,3,3]
        labels=[15,195,204,307,316]
        group={s:sum(w for w,h in zip(weights,labels) if (s&h)==h) for s in allsets}
        assert [group[x]+group[y] for x,y in [(143,458),(203,398),(395,206)]]==[1,2,2]
        inputs=[79]+[213]*4
        assert sum(group[s] for s in inputs)==1
        assert solver.solve(5,column_table(list(map(members,inputs)),group))[0]==2
    print("Two-copy zero-cost cover verified. The two invalid rank-five height models have (budget, optimum) = (1,2).")


if __name__=="__main__":
    main()
