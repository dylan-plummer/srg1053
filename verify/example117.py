"""Example 5.4 of the note, rebuilt from its text: srg(117,58,28,29) on F_13 x F_3^2, with the plane, Paley(13) signs and
position signs of the main construction, and one projective direction of F_3^2 per incident line. Compared with the
stored graph graphs/srg117_58_28_29.g6 (up to isomorphism, bliss) and checked exactly; |Aut| by bliss."""
import os, itertools
import numpy as np, igraph as ig
from common1053 import LINES, DSIGN, lam, read_g6, is_srg, GRAPHS
U = [np.array(u) for u in [(1, 0), (0, 1), (1, 1), (1, 2)]]
X = np.array(list(itertools.product(range(3), repeat=2)))
tidx = {}
for p in range(13):
    for k, li in enumerate([li for li, L in enumerate(LINES) if p in L]): tidx[(p, li)] = k
S = np.zeros((117, 117), dtype=np.int64)
for li, L in enumerate(LINES):
    for a in range(4):
        for b in range(a + 1, 4):
            i, j = L[a], L[b]
            ui, uj = U[tidx[(i, li)]], U[tidx[(j, li)]]
            Z = (X @ ui)[:, None] - (X @ uj)[None, :]
            blk = lam(i, j) * (2 * ((Z % 3) == 2) - 1)
            S[9*i:9*i+9, 9*j:9*j+9] = blk; S[9*j:9*j+9, 9*i:9*i+9] = blk.T
for p in range(13):
    D = (X[:, None, :] - X[None, :, :]) % 3
    blk = sum(DSIGN[L.index(p)] * (((D @ U[tidx[(p, li)]]) % 3) == 0) for li, L in enumerate(LINES) if p in L)
    S[9*p:9*p+9, 9*p:9*p+9] = blk
assert np.all(np.diag(S) == 0) and np.all(np.abs(S[~np.eye(117, dtype=bool)]) == 1)
print('S^2 = 117 I - J:', np.array_equal(S @ S, 117 * np.eye(117, dtype=np.int64) - np.ones((117, 117), dtype=np.int64)))
A = (1 - np.eye(117, dtype=np.int64) - S) // 2
print('srg(117,58,28,29):', is_srg(A, 58, 28, 29))
B = read_g6(os.path.join(GRAPHS, 'srg117_58_28_29.g6'))
g1, g2 = ig.Graph.Adjacency(A.tolist(), mode='undirected'), ig.Graph.Adjacency(B.tolist(), mode='undirected')
print('equal to the stored graph:', np.array_equal(A, B), '; isomorphic:', g1.isomorphic(g2), '; |Aut| =', g1.count_automorphisms())
for name, sub in [('within-fibre graph (fibre 0)', A[:9, :9])]:
    print(name, 'is srg(9,4,1,2):', is_srg(sub, 4, 1, 2))
