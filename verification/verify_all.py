#!/usr/bin/env python3
"""Master single-threaded verification runner for all algebraic, analytic, and valuated-matroid checks.

Requires Python 3.10+ (standard library only) and a C++17 compiler.
"""

from __future__ import annotations

import json
import os
import subprocess
import sys
import tempfile
import time
from pathlib import Path

if not __debug__:
    raise RuntimeError("Run with Python assertions enabled (do not pass -O).")
if sys.version_info < (3, 10):
    raise RuntimeError(f"Python 3.10+ required; found {sys.version.split()[0]}.")

ROOT = Path(__file__).resolve().parent
RANK3 = ROOT / "rank3_cubic"
RANK5 = ROOT / "rank5_slice"
NONREP = ROOT / "valuated_nonrep"
CXX = os.environ.get("CXX", "c++")


def make_env(bin_dir: Path | None = None) -> dict[str, str]:
    env = os.environ.copy()
    for var in (
        "OMP_NUM_THREADS",
        "OPENBLAS_NUM_THREADS",
        "MKL_NUM_THREADS",
        "VECLIB_MAXIMUM_THREADS",
        "NUMEXPR_NUM_THREADS",
    ):
        env[var] = "1"
    env["PYTHONDONTWRITEBYTECODE"] = "1"
    env["PYTHONHASHSEED"] = "0"
    if bin_dir is not None:
        env["ROTA_BIN_DIR"] = str(bin_dir)
    return env


def run_step(label: str, cmd: list[str | Path], cwd: Path, env: dict[str, str], check_json: str | None = None) -> dict:
    t0 = time.monotonic()
    proc = subprocess.run(
        [str(x) for x in cmd],
        cwd=str(cwd),
        env=env,
        capture_output=True,
        text=True,
        check=True,
    )
    dt = round(time.monotonic() - t0, 3)
    out = proc.stdout.strip()
    if check_json == "rank5_ord":
        data = json.loads(out)
        assert data["core"]["bases"] == 109
        assert data["multisets"] == 140364532
        assert data["representatives"] == 1606505
    elif check_json == "rank5_val":
        data = json.loads(out)
        assert data["multisets"] == 286243776
        assert data["representatives"] == 3453878
        assert data["symbolic_plucker_checks"] == {"total": 1260, "require_minimum_twice": 24}
    elif check_json == "rank5_mod":
        data = json.loads(out)
        assert data["core"]["bases"] == 115
        assert data["graphic_minor"][:2] == [192, 303]
        assert data["plucker_checks"] == 6300
        assert data["multisets"] == 286243776
        assert data["ordinary_subfamily"] == 182637273
        assert data["representatives"] == 36746719
        assert data["additional_witnesses"] == 3690641
    elif check_json == "poly_parity":
        data = json.loads(out)
        assert len(data) == 1 and data[0]["budget"] == 38 and data[0]["optimum"] == 1
    elif check_json == "poly_flat":
        data = json.loads(out)
        assert len(data) == 12 and all(0 <= r["optimum"] <= r["budget"] for r in data)
    elif check_json == "poly_fourier":
        data = json.loads(out)
        assert len(data) == 6 and all(0 <= r["optimum"] <= r["budget"] for r in data)
    elif check_json == "mat_trials":
        data = json.loads(out)
        trials = [t for block in data for t in block["trials"]]
        assert len(trials) in (144, 160)
        assert all(t["optimum"] is not None and t["optimum"] <= t["budget"] for t in trials)
    elif check_json == "mat_prescribed":
        data = json.loads(out)
        assert all(g["max_optimum"] <= g["budget"] for g in data)
    print(f"[PASS] {label:48s} ({dt:6.3f}s)", flush=True)
    return {"step": label, "elapsed_seconds": dt, "passed": True}


def main() -> int:
    t_start = time.monotonic()
    results = []
    with tempfile.TemporaryDirectory() as tmp:
        bin_dir = Path(tmp)
        env = make_env(bin_dir)

        # Build C++17 helpers once in TemporaryDirectory
        t_build = time.monotonic()
        for src, name, opt in [
            (RANK3 / "verify_cubic_exact_Z.cpp", "verify_cubic_exact_Z", "-O2"),
            (NONREP / "exact_cover.cpp", "exact_cover", "-O2"),
            (NONREP / "vamos_cone.cpp", "vamos_cone", "-O2"),
            (NONREP / "rank5_core.cpp", "rank5_core", "-O3"),
        ]:
            subprocess.run([CXX, opt, "-std=c++17", str(src), "-o", str(bin_dir / name)], check=True)
        print(f"[PASS] {'Compile C++17 verifiers':48s} ({time.monotonic() - t_build:6.3f}s)", flush=True)

        # 1. Rank-3 cubic, ideal sharpness, and formal graph/module checks
        results.append(run_step("rank3: Z-cubic, ||T_proj||^2=5040, M54 mod p", [bin_dir / "verify_cubic_exact_Z"], RANK3, env))
        results.append(run_step("rank3: Q-spectral decomposition & Phi_3=3/4", [sys.executable, RANK3 / "verify_exact_Q_and_ulb.py"], RANK3, env))
        results.append(run_step("rank3: D_3^2 not in full ideal I_3", [sys.executable, RANK3 / "test_ideal_n3_full.py"], RANK3, env))
        results.append(run_step("rank3: graph algebra, W20 & obstructions", [sys.executable, RANK3 / "verify_n3_graph_and_modules.py"], RANK3, env))

        # 2. Rank-5 three-coincident-bases slice, Ercan marks & linear/lifting checks
        results.append(run_step("rank5_slice: 748-orbit cert, spectrum, marks", [sys.executable, RANK5 / "verify_all.py"], RANK5, env))
        results.append(run_step("rank5_slice: 0/552, 0/44 & lifting obstructions", [sys.executable, RANK5 / "verify_linear_and_ulb.py"], RANK5, env))

        # 3. Exhaustive non-representable rank-4/5 valuated & polynomial checks
        results.append(run_step("nonrep: exact_cover vs brute force", [sys.executable, NONREP / "test_cover.py"], NONREP, env))
        t_cmp = time.monotonic()
        regen = subprocess.run([str(bin_dir / "vamos_cone"), "witnesses"], cwd=NONREP, env=env, capture_output=True, text=True, check=True)
        assert regen.stdout == (NONREP / "vamos_witnesses.txt").read_text()
        dt_cmp = round(time.monotonic() - t_cmp, 3)
        print(f"[PASS] {'nonrep: vamos_cone matches vamos_witnesses.txt':48s} ({dt_cmp:6.3f}s)", flush=True)
        results.append({"step": "nonrep: vamos_cone witnesses", "elapsed_seconds": dt_cmp, "passed": True})

        results.append(run_step("nonrep: V8 1,088,430 + quartics + packed dets", [sys.executable, NONREP / "verify_certificates.py"], NONREP, env))
        results.append(run_step("nonrep: LP gap & invalid Plucker obstructions", [sys.executable, NONREP / "verify_obstructions.py"], NONREP, env))
        results.append(run_step("nonrep: N ordinary 140,364,532 multisets", [sys.executable, NONREP / "verify_rank5.py"], NONREP, env, "rank5_ord"))
        results.append(run_step("nonrep: N weighted 286,243,776 multisets", [sys.executable, NONREP / "verify_rank5.py", "--grouped"], NONREP, env, "rank5_val"))
        results.append(run_step("nonrep: M non-SBO 286,243,776 multisets", [sys.executable, NONREP / "modular_core.py"], NONREP, env, "rank5_mod"))

        results.append(run_step("poly: K4-parity instance", [sys.executable, NONREP / "polynomial_cases.py", "parity"], NONREP, env, "poly_parity"))
        results.append(run_step("poly: 12 leading-flat Q[t] instances", [sys.executable, NONREP / "polynomial_cases.py", "flat"], NONREP, env, "poly_flat"))
        results.append(run_step("poly: 6 Z[zeta_5][t] Fourier instances", [sys.executable, NONREP / "polynomial_cases.py", "fourier"], NONREP, env, "poly_fourier"))

        for label, args, jmode in [
            ("nonrep: 10-pt ordinary leg (160)", ["ordinary", "leg", "--count", "160"], "mat_trials"),
            ("nonrep: 10-pt ordinary cross (160)", ["ordinary", "cross", "--count", "160"], "mat_trials"),
            ("nonrep: V8 valuated (144)", ["valuated", "V8", "--count", "48"], "mat_trials"),
            ("nonrep: 10-pt valuated leg (144)", ["valuated", "leg", "--count", "48"], "mat_trials"),
            ("nonrep: 10-pt valuated cross (144)", ["valuated", "cross", "--count", "48"], "mat_trials"),
            ("nonrep: prescribed V8 (32 schedules)", ["prescribed", "V8"], "mat_prescribed"),
            ("nonrep: prescribed cross (184 schedules)", ["prescribed", "cross"], "mat_prescribed"),
        ]:
            results.append(run_step(label, [sys.executable, NONREP / "matroid_cases.py", *args], NONREP, env, jmode))

    total = round(time.monotonic() - t_start, 3)
    print(f"\nALL {len(results)} VERIFICATION STEPS PASSED in {total:.3f}s.")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
