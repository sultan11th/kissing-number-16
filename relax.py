#!/usr/bin/env python3
"""Relax 4321 points in R^16 to lower their largest pairwise cosine (needs numpy).

Usage: python3 relax.py examples/bw16_4320.txt out.txt SECONDS

Starts from the 4320 Barnes-Wall vectors and the added vector h (the set in
examples/bw16_plus_one_4321.txt), perturbed by 1e-4, and minimises the sum of
relu(cos - thr)^p over pairs with Adam (thr = max(1/2, current largest cosine - 0.08)).
One cycle runs 400 steps for each of p = 2, 4, 8, 16, 32. The script runs at most three
cycles and stops early when the time budget runs out. It writes the best set found (unit
vectors, 17 significant digits). The data lines of examples/relaxed_4321.txt are the output
of a 720-second run, which finished one cycle and stopped early in the second. Check the
output with check_kissing.py, which reads the printed decimals exactly.
"""
import sys, time, numpy as np
src, out, budget = sys.argv[1], sys.argv[2], float(sys.argv[3])
B = np.loadtxt(src, comments='#')
h = np.array([-1,1,1,-3,1,1,-1,1,1,-1,1,1,-1,-1,-1,1.0])
Y = np.vstack([B, h])
Y /= np.linalg.norm(Y, axis=1, keepdims=True)
rng = np.random.default_rng(7)
Y += 1e-4 * rng.standard_normal(Y.shape)
n = len(Y)
iu = np.triu_indices(n, 1)
def maxcos(Y):
    X = Y / np.linalg.norm(Y, axis=1, keepdims=True)
    G = X @ X.T
    np.fill_diagonal(G, -2)
    return G.max(), X
best = (maxcos(Y)[0], Y.copy())
t0 = time.time()
m = np.zeros_like(Y)
v = np.zeros_like(Y)
k = 0
sched = [(2, 0.50, 2e-3), (4, 0.50, 1e-3), (8, 0.50, 5e-4), (16, 0.50, 2.5e-4), (32, 0.50, 1.2e-4)]
for p, t, lr in sched * 3:
    for it in range(400):
        if time.time() - t0 > budget: break
        k += 1
        r = np.linalg.norm(Y, axis=1, keepdims=True)
        X = Y / r
        G = X @ X.T
        np.fill_diagonal(G, -2)
        c = G.max()
        if c < best[0]: best = (c, Y.copy())
        thr = max(t, c - 0.08)
        D = np.where(G > thr, (G - thr) / (c - thr + 1e-12), 0.0)
        W = D ** (p - 1)
        gX = W @ X
        gY = (gX - np.sum(gX * X, axis=1, keepdims=True) * X) / r
        m = 0.9 * m + 0.1 * gY
        v = 0.999 * v + 0.001 * gY ** 2
        Y = Y - lr * (m / (1 - 0.9 ** k)) / (np.sqrt(v / (1 - 0.999 ** k)) + 1e-12)
        Y /= np.linalg.norm(Y, axis=1, keepdims=True)
    print('p=%d lr=%.1e iters=%d  max cos now %.6f  best %.6f  (%.0f s)' % (p, lr, k, maxcos(Y)[0], best[0], time.time() - t0), flush=True)
    if time.time() - t0 > budget: break
c, Yb = best
X = Yb / np.linalg.norm(Yb, axis=1, keepdims=True)
np.savetxt(out, X, fmt='%.17g')
print('saved best, max cos %.9f' % c)
