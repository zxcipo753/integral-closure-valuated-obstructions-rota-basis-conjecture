"""Count the degree-two Reynolds orbit sums before polynomial straightening."""

from itertools import permutations

n = 5
ps = list(permutations(range(n)))
ids = {q: i for i, q in enumerate(ps)}
mul = [[ids[tuple(a[j] for j in b)] for b in ps] for a in ps]
inv = [p.index(0) for p in mul]
cache = {}


def fixed_multisets(action):
    seen = [False] * 120
    lengths = []
    for k in range(120):
        if not seen[k]:
            size = 0
            while not seen[k]:
                seen[k] = True
                k = action[k]
                size += 1
            if size <= 5:
                lengths.append(size)
    key = tuple(sorted(lengths))
    if key not in cache:
        d = [1, 0, 0, 0, 0, 0]
        for size in key:
            for j in range(size, 6):
                d[j] += d[j - size]
        cache[key] = d[5]
    return cache[key]


total = [0, 0]
for a in range(120):
    for b in range(120):
        forward = [mul[v][b] for v in mul[a]]
        total[0] += fixed_multisets(forward)
        total[1] += fixed_multisets([forward[v] for v in inv])
assert total[0] % (120**2) == 0 and sum(total) % (2 * 120**2) == 0
ordered = total[0] // (120**2)
unordered = sum(total) // (2 * 120**2)
assert (ordered, unordered) == (16300, 9519)
print("Ordered / unordered full Reynolds pair-orbit counts:", ordered, unordered)
