#!/usr/bin/env python3
"""Write the example files for dimension 16 (Python 3, standard library only).

  examples/bw16_4320.txt          the 4320 minimal vectors of the Barnes-Wall lattice
  examples/bw16_plus_one_4321.txt  the same 4320 vectors and one lattice vector of norm 24, the best
                                   added direction we found: it makes cosine 1/sqrt(3) with 135 of
                                   them, so c(X) = 0.5774
  examples/latin_cube_4320.txt     one 4320-point arrangement X(pi, A) of Takhanov's Latin-cube
                                   construction (arXiv:2611.00927, Section 2), random parameters

Barnes-Wall lattice (integer coordinates, minimal norm 8): the vectors x in Z^16 with
x mod 2 in the first-order Reed-Muller code RM(1,4) and x_1 + ... + x_16 = 0 mod 4.
Its minimal vectors are the 480 vectors (+-2, +-2, 0^14) and the 3840 vectors (+-1)^8
on the support of a weight-8 codeword with an even number of minus signs.
"""
import itertools
import random
from fractions import Fraction as Fr
from pathlib import Path

OUT = Path(__file__).resolve().parent / "examples"


def rm14_weight8_supports():
    pts = list(itertools.product((0, 1), repeat=4))
    sups = []
    for a in itertools.product((0, 1), repeat=4):
        if a == (0, 0, 0, 0):
            continue
        for b in (0, 1):
            sups.append([k for k, p in enumerate(pts) if (sum(x * y for x, y in zip(a, p)) + b) % 2 == 1])
    assert len(sups) == 30 and all(len(s) == 8 for s in sups)
    return sups


def bw16_minimal_vectors():
    vecs = []
    for i, j in itertools.combinations(range(16), 2):
        for si, sj in itertools.product((2, -2), repeat=2):
            v = [0] * 16
            v[i], v[j] = si, sj
            vecs.append(v)
    for sup in rm14_weight8_supports():
        for signs in itertools.product((1, -1), repeat=8):
            if signs.count(-1) % 2 == 0:
                v = [0] * 16
                for k, s in zip(sup, signs):
                    v[k] = s
                vecs.append(v)
    assert len(vecs) == 4320 and all(sum(c * c for c in v) == 8 for v in vecs)
    return vecs


def in_bw16(v):
    odd = [k for k, c in enumerate(v) if c % 2]
    return (not odd or odd == list(range(16)) or odd in rm14_weight8_supports()) and sum(v) % 4 == 0


def added_vector():
    """A lattice vector of shape (+-3, (+-1)^15) and norm 24. A numerical search from 400 random
    starting directions found no direction farther from the 4320 minimal vectors."""
    v = [-1, 1, 1, -3, 1, 1, -1, 1, 1, -1, 1, 1, -1, -1, -1, 1]
    assert in_bw16(v) and sum(c * c for c in v) == 24
    return v


# Quaternions as 4-tuples (real, i, j, k) of Fractions.
def qmul(p, q):
    a1, b1, c1, d1 = p
    a2, b2, c2, d2 = q
    return (a1 * a2 - b1 * b2 - c1 * c2 - d1 * d2,
            a1 * b2 + b1 * a2 + c1 * d2 - d1 * c2,
            a1 * c2 - b1 * d2 + c1 * a2 + d1 * b2,
            a1 * d2 + b1 * c2 - c1 * b2 + d1 * a2)


ONE, I, J, K = [tuple(Fr(int(k == n)) for k in range(4)) for n in range(4)]
UNITS = [ONE, I, J, K]                        # q_a for a = 0, 1, 2, 3 (labels 1, i, j, k)
Q8 = [tuple(s * c for c in e) for e in UNITS for s in (1, -1)]
OMEGA = (Fr(1, 2),) * 4                       # (1 + i + j + k) / 2
ONE_PLUS_I_HALF = (Fr(1, 2), Fr(1, 2), Fr(0), Fr(0))   # tau / sqrt(2) = (1 + i) / 2


def omega_pow(r):
    w = ONE
    for _ in range(r):
        w = qmul(w, OMEGA)
    return w


def klein(a, b):
    """Product in K = Q8/{+-1} with labels 0, 1, 2, 3 for 1, i, j, k: bitwise xor."""
    return a ^ b


def random_latin_cube(rng):
    """A set of 64 words (a0, a1, a2, F(a0, a1, a2)) with F a bijection in each argument."""
    cells = list(itertools.product(range(4), repeat=3))

    def fill(F, idx):
        if idx == len(cells):
            return True
        a, b, c = cells[idx]
        used = {F[(x, b, c)] for x in range(4) if (x, b, c) in F}
        used |= {F[(a, x, c)] for x in range(4) if (a, x, c) in F}
        used |= {F[(a, b, x)] for x in range(4) if (a, b, x) in F}
        for v in rng.sample(range(4), 4):
            if v not in used:
                F[(a, b, c)] = v
                if fill(F, idx + 1):
                    return True
                del F[(a, b, c)]
        return False

    F = {}
    assert fill(F, 0)
    words = [(a, b, c, F[(a, b, c)]) for (a, b, c) in cells]
    for w1, w2 in itertools.combinations(words, 2):
        assert sum(x != y for x, y in zip(w1, w2)) >= 2
    return words


def latin_cube_arrangement(pi, cubes):
    """X(pi, A) of arXiv:2611.00927, Section 2, as exact unit vectors in Q^16."""
    C = [[qmul(omega_pow(r), q) for q in Q8] for r in range(3)]                     # C_r
    Dh = [[qmul(ONE_PLUS_I_HALF, qmul(omega_pow(r), q)) for q in Q8] for r in range(3)]  # D_r / sqrt 2
    zero = (Fr(0),) * 4

    def embed(blocks):
        v = []
        for b in blocks:
            v.extend(b)
        return tuple(v)

    X = []
    for u in range(4):                                                              # E
        for r in range(3):
            for c in C[r]:
                X.append(embed([c if t == u else zero for t in range(4)]))
    for (u, v) in itertools.combinations(range(4), 2):                              # Y_uv
        for r in range(3):
            for d in Dh[r]:
                for d2 in Dh[pi[(u, v)][r]]:
                    X.append(embed([d if t == u else d2 if t == v else zero for t in range(4)]))
    half = Fr(1, 2)
    for r in range(3):                                                              # M_r
        w = omega_pow(r)
        axes = [qmul(w, q) for q in UNITS]
        for word in cubes[r]:
            for signs in itertools.product((1, -1), repeat=4):
                X.append(embed([tuple(half * s * c for c in axes[a]) for s, a in zip(signs, word)]))
    assert len(X) == 4320 and len(set(X)) == 4320
    assert all(sum(c * c for c in x) == 1 for x in X)
    for i in range(16):                                         # sum of x x^T = 270 I, as in the paper
        for j in range(i, 16):
            assert sum(x[i] * x[j] for x in X) == (270 if i == j else 0)
    return X


def fmt(v):
    return " ".join(str(c) for c in v)


def main():
    OUT.mkdir(exist_ok=True)
    bw = bw16_minimal_vectors()
    (OUT / "bw16_4320.txt").write_text(
        "# 4320 minimal vectors of the Barnes-Wall lattice (norm 8), one per line\n"
        + "".join(fmt(v) + "\n" for v in bw))
    assert all(in_bw16(v) for v in bw)
    y = added_vector()
    (OUT / "bw16_plus_one_4321.txt").write_text(
        "# the 4320 Barnes-Wall minimal vectors and one lattice vector of norm 24 (last line),"
        " the best added direction we found\n"
        + "".join(fmt(v) + "\n" for v in bw + [y]))
    rng = random.Random(20261216)
    perms = list(itertools.permutations(range(3)))
    pi = {uv: rng.choice(perms) for uv in itertools.combinations(range(4), 2)}
    cubes = [random_latin_cube(rng) for _ in range(3)]
    X = latin_cube_arrangement(pi, cubes)
    head = ("# Latin-cube arrangement X(pi, A) of arXiv:2611.00927, Section 2, made by make_examples.py\n"
            "# pi_uv for (u,v) = (0,1),(0,2),(0,3),(1,2),(1,3),(2,3): "
            + " ".join("".join(map(str, pi[uv])) for uv in sorted(pi)) + "\n"
            "# Latin cubes A_0, A_1, A_2 (labels 0,1,2,3 = 1,i,j,k), words a0a1a2a3:\n"
            + "".join("#   A_%d: " % r + " ".join("".join(map(str, w)) for w in cubes[r]) + "\n" for r in range(3)))
    (OUT / "latin_cube_4320.txt").write_text(head + "".join(fmt(v) + "\n" for v in X))
    print("wrote bw16_4320.txt, bw16_plus_one_4321.txt and latin_cube_4320.txt in", OUT)


if __name__ == "__main__":
    main()
