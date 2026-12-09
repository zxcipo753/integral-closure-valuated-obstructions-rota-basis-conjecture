"""Verify all certificates with Python 3.8+ and a standard C++17 compiler."""

import os
import subprocess
import sys
from fractions import Fraction
from pathlib import Path
from tempfile import TemporaryDirectory

if not __debug__:
    raise RuntimeError("Run with Python assertions enabled.")

root = Path(__file__).resolve().parent
cert = root / "quadratic_certificate.txt"
environment = dict(
    os.environ, OMP_NUM_THREADS="1", OPENBLAS_NUM_THREADS="1", MKL_NUM_THREADS="1"
)
compiler = os.environ.get("CXX", "c++")


def run(*cmd):
    subprocess.run(
        [str(arg) for arg in cmd], cwd=root, env=environment, check=True, timeout=30
    )


def pairs(tokens):
    if len(tokens) % 2:
        raise ValueError("Incomplete coefficient pair")
    return zip(tokens[::2], tokens[1::2])


with cert.open() as f:
    denominator = int(next(f))
    weights = [list(map(int, line.split())) for line in f]
assert denominator > 0 and len(weights) == 748 and all(len(row) == 5 for row in weights)

with TemporaryDirectory(dir=root) as temp:
    work = Path(temp)
    expander = work / "expand"
    evaluator = work / "evaluate"
    run(compiler, "-O2", "-std=c++17", root / "quad_slice.cpp", "-o", expander)
    run(compiler, "-O2", "-std=c++17", root / "check_off_slice.cpp", "-o", evaluator)
    rows = work / "rows.txt"
    run(expander, "certificate", cert, rows)
    with rows.open() as source:
        width = int(next(source))
        assert width == 1178
        residual = [0] * width
        for j, c in pairs(list(map(int, next(source).split()))):
            residual[j] -= denominator * c
        for spec in weights:
            tokens = list(map(int, next(source).split()))
            assert tokens[:4] == spec[:4]
            for j, c in pairs(tokens[4:]):
                residual[j] += spec[4] * c
        assert not any(residual) and not source.read().strip()
    print("All 1178 integer coefficient identities hold.", flush=True)

    for mode, expected in [
        ("identity", 1),
        ("slice", 0),
        ("invertible", 36),
        ("defect", None),
    ]:
        data = work / "evaluation.txt"
        run(evaluator, cert, mode, data)
        values = [
            list(map(int, line.split())) for line in data.read_text().splitlines()
        ]
        assert len(values) == len(weights)
        value = (
            10
            * sum(Fraction(w[4] * s, degree) for w, (s, degree) in zip(weights, values))
            / denominator
        )
        if expected is None:
            q = 1000003
            residue = value.numerator * pow(value.denominator, -1, q) % q
            assert residue == 597679
            print("Off-slice coefficient modulo 1000003 =", residue, flush=True)
        else:
            assert value == expected
    for file in [
        "verify_module.py",
        "verify_spectrum.py",
        "verify_marks.py",
        "verify_marked_degrees.py",
        "count_pair_orbits.py",
    ]:
        run(sys.executable, root / file)
print("All checks passed.")
