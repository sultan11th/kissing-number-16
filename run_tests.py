#!/usr/bin/env python3
"""Run check_kissing.py on the examples and compare with known answers (about 30 seconds)."""

import os
import subprocess
import sys
import tempfile

HERE = os.path.dirname(os.path.abspath(__file__))
CASES = [
    # file, dim, target, expected exit code, expected largest cosine (15 decimals, rounded up)
    ("bw16_4320.txt", 16, 4320, 0, "0.500000000000000"),
    ("latin_cube_4320.txt", 16, 4320, 0, "0.500000000000000"),
    ("bw16_plus_one_4321.txt", 16, 4321, 1, "0.577350269189626"),
    ("relaxed_4321.txt", 16, 4321, 1, "0.512082177483362"),
    ("d4_plus_one.txt", 4, 25, 1, "0.707106781186548"),
    ("hexagon_sqrt3.json", 2, 6, 0, "0.500000000000000"),
    ("hexagon_plus_one_sqrt3.json", 2, 7, 1, "0.965925826289069"),
    ("icosahedron_sqrt5.json", 3, 12, 0, "0.447213595499958"),
    ("long_decimal_sqrt3.json", 2, 2, 1, "0.500000000000001"),
    ("near_cancel_sqrt3.json", 2, 3, 1, "0.998033545179256"),
]
# input that must be refused with exit code 2: file name, dim, content
INPUT_ERRORS = [
    ("zero_denominator.json", 2, '{"sqrt": 3, "vectors": [[["1/0", 0], [0, 0]], [[1, 0], [0, 0]]]}'),
    ("huge_exponent.txt", 2, "1e999999999 0\n0 1\n"),
    ("not_squarefree.json", 2, '{"sqrt": 12, "vectors": [[[1, 0], [0, 0]]]}'),
    ("zero_vector.txt", 2, "0 0\n1 0\n"),
    ("wrong_length.txt", 3, "1 0 0\n0 1\n"),
]


def run(path, dim, target):
    try:
        return subprocess.run([sys.executable, "-I", os.path.join(HERE, "check_kissing.py"), path,
                               "--dim", str(dim), "--target", str(target)],
                              capture_output=True, text=True, timeout=600)
    except subprocess.TimeoutExpired:
        return subprocess.CompletedProcess([], -1, "timed out", "")

failed = 0
for name, dim, target, code, cos in CASES:
    r = run(os.path.join(HERE, "examples", name), dim, target)
    ok = r.returncode == code and f"largest cosine: {cos} " in r.stdout
    failed += not ok
    print(("ok    " if ok else "FAIL  ") + f"{name}: exit {r.returncode}, " +
          next((l for l in r.stdout.splitlines() if l.startswith("largest cosine")), "no cosine line"))
with tempfile.TemporaryDirectory() as tmp:
    for name, dim, content in INPUT_ERRORS:
        path = os.path.join(tmp, name)
        with open(path, "w", encoding="utf-8") as fh:
            fh.write(content)
        r = run(path, dim, 1)
        ok = r.returncode == 2 and r.stdout.startswith("input error")
        failed += not ok
        print(("ok    " if ok else "FAIL  ") + f"{name} refused: exit {r.returncode}, {r.stdout.strip()[:60]}")
print("all tests passed" if failed == 0 else f"{failed} test(s) failed")
sys.exit(1 if failed else 0)
