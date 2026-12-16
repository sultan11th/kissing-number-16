# Kissing number in dimension 16: materials for a Physics Commons problem proposal

The problem: find at least 4321 nonzero vectors in R^16 whose pairwise angles are all at least 60 degrees
(cosine at most 1/2). This would prove that the kissing number in dimension 16 is at least 4321. The best
known lower bound, 4320, comes from the minimal vectors of the Barnes–Wall lattice (1959). Takhanov
([arXiv:2611.00927](https://arxiv.org/abs/2611.00927), 2026) counted 4,072,728,621 isometry classes of
4320-point arrangements in a family built from Latin cubes of order 4, all infinitesimally jammed.

## Files

- `check_kissing.py`: exact checker (Python 3, standard library only), the same as in
  [kissing-number-12](https://github.com/sultan11th/kissing-number-12) with defaults dimension 16 and
  target 4321. It reads one vector per line (integers, decimals or fractions, read exactly as written), or a
  JSON file with coordinates in Q(sqrt m) (numbers also read exactly as written). It checks every pair in
  exact arithmetic and reports the largest cosine, rounded up to 15 decimals.
- `make_examples.py`: writes the first three dimension-16 example files from their definitions (standard
  library only).
- `relax.py`: the short relaxation that produced `examples/relaxed_4321.txt` (needs numpy).
- `run_tests.py` and `examples/`: ten test cases, the four below and six small ones (the 24-cell plus one
  vector, the regular hexagon with and without a seventh vector in Q(sqrt 3), the icosahedron in Q(sqrt 5),
  two vectors in Q(sqrt 3) with an unquoted 21-digit decimal that must be read exactly, and three vectors in
  Q(sqrt 3) with 51-digit coefficients that nearly cancel), plus five malformed inputs that must be refused.

## Usage

```
python3 check_kissing.py arrangement.txt                  # dimension 16, target 4321
python3 check_kissing.py arrangement.json                 # coordinates a + b*sqrt(m)
python3 make_examples.py
python3 run_tests.py
```

Exit code 0 means a kissing arrangement with at least the target number of vectors, 1 means that it is
not (or has too few vectors), and 2 means that the input could not be read.

## Examples in dimension 16

| File | Vectors | Kissing arrangement | Largest cosine (rounded up) | Pairs above 1/2 |
|---|---|---|---|---|
| bw16_4320.txt | 4320 | yes | 0.500000000000000 | 0 |
| latin_cube_4320.txt | 4320 | yes | 0.500000000000000 | 0 |
| bw16_plus_one_4321.txt | 4321 | no | 0.577350269189626 | 135 |
| relaxed_4321.txt | 4321 | no | 0.512082177483362 | 361,094 |

- `bw16_4320.txt`: the minimal vectors of the Barnes–Wall lattice in integer coordinates (the vectors x in
  Z^16 with x mod 2 in the Reed–Muller code RM(1,4) and coordinate sum divisible by 4). They are the 480
  vectors (±2, ±2, 0^14) and the 3840 vectors (±1)^8 on the support of a weight-8 codeword with an even number
  of minus signs, all of norm 8.
- `latin_cube_4320.txt`: one arrangement X(π, A) from Section 2 of arXiv:2611.00927, with the six permutations
  and the three Latin cubes chosen at random (listed in the file header). All coordinates are rational, since
  the factors 1/√2 cancel. The generator also checks the identity Σ x xᵀ = 270 I stated in the paper.
- `bw16_plus_one_4321.txt`: the Barnes–Wall vectors and the lattice vector
  h = (−1, 1, 1, −3, 1, 1, −1, 1, 1, −1, 1, 1, −1, −1, −1, 1) of norm 24. It makes cosine exactly 1/√3 with
  135 of the 4320 vectors and smaller cosines with the rest. A numerical search from 400 random starting
  directions found no direction with a smaller largest cosine, which suggests that a better 4321-point set
  has to move the 4320 vectors.
- `relaxed_4321.txt`: the output of a 12-minute run of `relax.py` on one CPU core, started from
  `bw16_plus_one_4321.txt` and printed with 17 significant digits (two comment lines were added at the top).
  The checker reads these decimals exactly. The run finished one cycle of exponents p and stopped early in the
  second, and its largest cosine was still decreasing at the end of the first cycle.

Each check takes about 4 seconds for the integer files and about 13 seconds for `relaxed_4321.txt`
(9,333,360 pairs for 4321 vectors).
