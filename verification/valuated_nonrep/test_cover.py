"""Exact-cover front end. All compact column IDs use positional base n."""
import itertools as it
import os
import subprocess
import tempfile
from pathlib import Path


class Cover:
    def __init__(self):
        self._tmpdir = None

    def _binary(self):
        env_dir = os.environ.get("ROTA_BIN_DIR")
        if env_dir:
            cand = Path(env_dir) / "exact_cover"
            if cand.exists():
                return cand
        local = Path(__file__).with_name("exact_cover")
        if local.exists():
            return local
        self._tmpdir = tempfile.TemporaryDirectory()
        out = Path(self._tmpdir.name) / "exact_cover"
        compiler = os.environ.get("CXX", "c++")
        subprocess.run(
            [compiler, "-O2", "-std=c++17", str(Path(__file__).with_name("exact_cover.cpp")), "-o", str(out)],
            check=True,
        )
        return out

    def __enter__(self):
        self.process = subprocess.Popen(
            [str(self._binary().resolve())],
            stdin=subprocess.PIPE, stdout=subprocess.PIPE, text=True, bufsize=1,
        )
        return self

    def __exit__(self, *_):
        self.process.stdin.close()
        self.process.stdout.close()
        rc = self.process.wait()
        if self._tmpdir is not None:
            self._tmpdir.cleanup()
            self._tmpdir = None
        if rc != 0:
            raise RuntimeError("cover process failed")

    def solve(self, n, costs):
        assert len(costs) == n**n
        self.process.stdin.write(f"{n} " + " ".join(map(str, costs)) + "\n")
        fields = list(map(int, self.process.stdout.readline().split()))
        if fields == [-1]:
            return None, []
        value, *columns = fields
        assert len(columns) == n and all(0 <= col < n**n for col in columns)
        assert all(costs[col] >= 0 for col in columns)
        assert sum(costs[col] for col in columns) == value
        for i in range(n):
            assert sorted((col // n**i) % n for col in columns) == list(range(n))
        return value, columns


def direct(n, costs):
    perms = list(it.permutations(range(n)))
    best = None
    for tail in it.product(perms, repeat=n-1):
        total = 0
        for col in zip(range(n), *tail):
            j = 0
            for x in col:
                j = n*j + x
            if costs[j] < 0:
                break
            total += costs[j]
        else:
            best = total if best is None else min(best, total)
    return best


if __name__ == "__main__":
    import random
    rng = random.Random(651044)
    count = 0
    with Cover() as cover:
        for n, cases in [(2, 8), (3, 16), (4, 4)]:
            for k in range(cases):
                costs = [rng.choice([-1, -1, 0, 1, 7, 3]) for _ in range(n**n)]
                if k == 0:
                    costs[:n**(n-1)] = [-1]*n**(n-1)
                assert cover.solve(n, costs)[0] == direct(n, costs)
                count += 1
    print(f"{count} exact-cover optima/infeasibilities agree with direct enumeration")
