#!/usr/bin/env python3
"""Exact checker for kissing arrangements (Python 3, standard library only).

A finite set X of nonzero vectors in R^d is a kissing arrangement if
    <x, y> <= |x| |y| / 2    for all distinct x, y in X,
that is, <x, y> <= 0 or 4 <x, y>^2 <= |x|^2 |y|^2. The vectors need not be
normalised. Every pair is checked in exact arithmetic.

Usage:
    python3 check_kissing.py FILE [--dim 16] [--target 4321]

Input formats
  Text file: one vector per line, DIM numbers separated by spaces or commas.
      Each number is an integer, a decimal (0.25, -3e-4) or a fraction (p/q).
      Numbers are read exactly as written, so a file of decimals printed by an
      optimiser is checked exactly as printed. Blank lines and lines starting
      with # are ignored. Exponents may not exceed 10000 in absolute value.
  JSON file (.json): {"sqrt": m, "vectors": [[[a, b], ...], ...]}, where each
      coordinate is a + b*sqrt(m) for one squarefree integer m (2 <= m <= 10^12)
      and a, b are integers, decimals or fractions (as strings or numbers, read
      exactly as written). Use this for exact arrangements with irrational
      coordinates.

Output: the number of vectors, whether the set is a kissing arrangement, the
largest cosine between two vectors with the pair that attains it, and the number
of pairs with cosine above 1/2. The largest cosine is printed rounded up to 15
decimals. All of this is exact, also in Q(sqrt m): the pair is chosen by exact
comparison and its cosine is rounded up exactly. The verdict never depends on
rounding.
Exit code 0 if the set is a kissing arrangement with at least TARGET vectors,
1 if it is not, 2 if the input cannot be read.
"""

import argparse
import json
import math
import re
import sys
from decimal import Decimal
from fractions import Fraction
from operator import mul

EXPONENT = re.compile(r"[eE]([+-]?[0-9_]+)$")
MAX_EXPONENT = 10000
MAX_SQRT = 10 ** 12


def parse_number(tok):
    tok = str(tok).strip()
    if not tok:
        raise ValueError("empty number")
    e = EXPONENT.search(tok)
    if e and abs(int(e.group(1))) > MAX_EXPONENT:
        raise ValueError(f"exponent above {MAX_EXPONENT} in {tok[:40]}")
    try:
        return Fraction(tok)  # exact, rejects nan and inf
    except ZeroDivisionError:
        raise ValueError(f"zero denominator in {tok[:40]}") from None


def lcm(a, b):
    return a // math.gcd(a, b) * b


def scale_to_integers(fracs):
    """Multiply by the lcm of the denominators: same direction, integer entries."""
    L = 1
    for f in fracs:
        L = lcm(L, f.denominator)
    return [f.numerator * (L // f.denominator) for f in fracs]


def read_text(path, dim):
    vecs = []
    with open(path, encoding="utf-8-sig") as fh:
        for lineno, line in enumerate(fh, 1):
            line = line.strip()
            if not line or line.startswith("#"):
                continue
            toks = line.replace(",", " ").split()
            if len(toks) != dim:
                raise ValueError(f"line {lineno}: {len(toks)} numbers, expected {dim}")
            try:
                fr = [parse_number(t) for t in toks]
            except ValueError as e:
                raise ValueError(f"line {lineno}: {e}") from None
            vecs.append(scale_to_integers(fr))
    return vecs


def is_squarefree(m):
    if m < 2:
        return False
    k = 2
    while k * k <= m:
        if m % (k * k) == 0:
            return False
        k += 1
    return True


def read_json(path, dim):
    with open(path, encoding="utf-8-sig") as fh:
        data = json.load(fh, parse_float=str)  # keep decimals exactly as written
    mv = parse_number(data["sqrt"])
    if mv.denominator != 1:
        raise ValueError(f"sqrt must be an integer, got {data['sqrt']}")
    m = int(mv)
    if not 1 < m <= MAX_SQRT or not is_squarefree(m):
        raise ValueError(f"sqrt must be a squarefree integer from 2 to 10^12, got {m}")
    if not isinstance(data["vectors"], list):
        raise ValueError("vectors must be a list")
    vecs = []
    for i, v in enumerate(data["vectors"]):
        if not isinstance(v, list) or len(v) != dim:
            raise ValueError(f"vector {i}: expected a list of {dim} coordinates")
        flat = []
        for c in v:
            if not isinstance(c, list) or len(c) != 2:
                raise ValueError(f"vector {i}: each coordinate must be [a, b]")
            flat += [parse_number(c[0]), parse_number(c[1])]
        ints = scale_to_integers(flat)
        vecs.append((ints[0::2], ints[1::2]))
    return m, vecs


def sign_quadratic(p, q, m):
    """Sign of p + q*sqrt(m) for integers p, q and squarefree m > 1."""
    if q == 0:
        return (p > 0) - (p < 0)
    if p == 0:
        return (q > 0) - (q < 0)
    if p > 0 and q > 0:
        return 1
    if p < 0 and q < 0:
        return -1
    d = p * p - m * q * q  # nonzero, since sqrt(m) is irrational
    return ((d > 0) - (d < 0)) if p > 0 else ((d < 0) - (d > 0))


PLACES = 15
SCALE = 10 ** PLACES


def as_decimal(k):
    """The integer k divided by SCALE, printed with PLACES decimals."""
    return Decimal(k).scaleb(-PLACES)


def ceil_cos_rational(s, nn):
    """Smallest integer k with k / SCALE >= s / sqrt(nn), for integers s and nn > 0."""
    t = SCALE * SCALE * s * s
    j = math.isqrt(t // nn)  # largest j >= 0 with j*j*nn <= t
    if s >= 0:
        return j if j * j * nn == t else j + 1
    return -j


def mul_quadratic(u, v, m):
    """Product of u = (a, b) and v = (c, d), standing for a + b sqrt(m) and c + d sqrt(m)."""
    return u[0] * v[0] + m * u[1] * v[1], u[0] * v[1] + u[1] * v[0]


def ceil_cos_quadratic(s, n, m):
    """Smallest integer k with k / SCALE >= s / sqrt(n), for s and n > 0 in Z[sqrt m]
    given as integer pairs, where s / sqrt(n) is a cosine (between -1 and 1).
    Bisection over k, every step decided by exact sign tests."""
    sign_s = sign_quadratic(s[0], s[1], m)
    t1, t2 = (SCALE * SCALE * c for c in mul_quadratic(s, s, m))  # SCALE^2 s^2

    def at_least(k):  # k sqrt(n) >= SCALE s
        kk = k * k
        if k >= 0:
            return sign_s <= 0 or sign_quadratic(kk * n[0] - t1, kk * n[1] - t2, m) >= 0
        return sign_s < 0 and sign_quadratic(t1 - kk * n[0], t2 - kk * n[1], m) >= 0

    lo, hi = -SCALE, SCALE  # at_least(SCALE) holds because the cosine is at most 1
    while lo < hi:
        mid = (lo + hi) // 2
        if at_least(mid):
            hi = mid
        else:
            lo = mid + 1
    return lo


def check_rational(vecs):
    norms = [sum(c * c for c in v) for v in vecs]
    for i, n in enumerate(norms):
        if n == 0:
            raise ValueError(f"vector {i + 1} is zero")
    n_vec = len(vecs)
    bad = 0
    bi = bj = None  # pair with the largest cosine bs / sqrt(bn) so far, compared exactly
    bs = bn = 0
    for i in range(n_vec):
        vi, ni = vecs[i], norms[i]
        for j in range(i + 1, n_vec):
            s = sum(map(mul, vi, vecs[j]))
            if s > 0:
                nn = ni * norms[j]
                if 4 * s * s > nn:
                    bad += 1
                if bi is None or bs <= 0 or s * s * bn > bs * bs * nn:
                    bs, bn, bi, bj = s, nn, i, j
            elif bi is None or bs <= 0:  # no positive inner product yet
                nn = ni * norms[j]
                if bi is None or s * s * bn < bs * bs * nn:
                    bs, bn, bi, bj = s, nn, i, j
    if bi is None:
        return bad, None, None
    return bad, as_decimal(ceil_cos_rational(bs, bn)), (bi + 1, bj + 1)


def check_quadratic(m, vecs):
    def dot(u, v):
        (a1, b1), (a2, b2) = u, v
        p = sum(map(mul, a1, a2)) + m * sum(map(mul, b1, b2))
        q = sum(map(mul, a1, b2)) + sum(map(mul, b1, a2))
        return p, q

    norms = [dot(v, v) for v in vecs]
    for i, (p, q) in enumerate(norms):
        if p == 0 and q == 0:
            raise ValueError(f"vector {i + 1} is zero")
    n_vec = len(vecs)
    bad = 0
    best = None  # (sign of s, s, s^2, n, i, j) for the largest cosine s / sqrt(n) so far
    for i in range(n_vec):
        vi, ni = vecs[i], norms[i]
        for j in range(i + 1, n_vec):
            s = dot(vi, vecs[j])
            g = sign_quadratic(s[0], s[1], m)
            if best is not None and g < best[0]:
                continue  # smaller cosine than the best so far, and not above 1/2
            n = mul_quadratic(ni, norms[j], m)  # |x|^2 |y|^2 > 0
            ss = mul_quadratic(s, s, m) if g else (0, 0)
            if g > 0 and sign_quadratic(n[0] - 4 * ss[0], n[1] - 4 * ss[1], m) < 0:
                bad += 1  # 4 <x,y>^2 > |x|^2 |y|^2 with <x,y> > 0
            if best is None or g > best[0]:
                best = (g, s, ss, n, i, j)
            elif g != 0:  # same sign: compare s^2 n_best with s_best^2 n exactly
                lhs = mul_quadratic(ss, best[3], m)
                rhs = mul_quadratic(best[2], n, m)
                if g * sign_quadratic(lhs[0] - rhs[0], lhs[1] - rhs[1], m) > 0:
                    best = (g, s, ss, n, i, j)
    if best is None:
        return bad, None, None
    _, s, _, n, i, j = best
    return bad, as_decimal(ceil_cos_quadratic(s, n, m)), (i + 1, j + 1)


def main():
    ap = argparse.ArgumentParser(description="Exact checker for kissing arrangements.")
    ap.add_argument("file")
    ap.add_argument("--dim", type=int, default=16)
    ap.add_argument("--target", type=int, default=4321)
    args = ap.parse_args()
    try:
        if args.file.endswith(".json"):
            m, vecs = read_json(args.file, args.dim)
            bad, cos, pair = check_quadratic(m, vecs)
            field = f"Q(sqrt({m}))"
        else:
            vecs = read_text(args.file, args.dim)
            bad, cos, pair = check_rational(vecs)
            field = "Q"
    except KeyError as e:
        print(f"input error: missing key {e}")
        return 2
    except (OSError, ValueError, TypeError, RecursionError) as e:
        print(f"input error: {e}")
        return 2
    n = len(vecs)
    print(f"file: {args.file}")
    print(f"vectors: {n} in dimension {args.dim}, exact arithmetic in {field}")
    if cos is not None:
        print(f"largest cosine: {cos:f} (vectors {pair[0]} and {pair[1]}, numbered from 1)")
    print(f"pairs with cosine above 1/2: {bad}")
    valid = bad == 0
    print("kissing arrangement: " + ("yes" if valid else "no"))
    if valid and n >= args.target:
        print(f"result: valid kissing arrangement with {n} >= {args.target} vectors")
        return 0
    if valid:
        print(f"result: valid, but {n} < {args.target} vectors")
    else:
        print("result: not a kissing arrangement")
    return 1


if __name__ == "__main__":
    sys.exit(main())
