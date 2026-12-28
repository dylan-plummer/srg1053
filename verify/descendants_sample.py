"""Separate implementation of the descendant invariant of Section 4 at sampled roots: for each conference matrix and
sign, build G_x, compute L(x,y) (triangles in the neighborhood of y) for all y, compare the four-clique total with the
package's per-root lists, check L(x,y) = L(y,x) on a random pair, and compute |Aut| of the two graphs with bliss."""
import os, random
import numpy as np, igraph as ig
from common1053 import read_conference, descendant, GRAPHS, HERE
PKG = os.path.join(HERE, '..', 'construct', 'srg1053_526_20261227')
def Lrow(G):
    G = G.astype(np.float64); out = np.zeros(len(G), dtype=np.int64)
    for y in range(len(G)):
        N = np.nonzero(G[y])[0]; M = G[np.ix_(N, N)]; out[y] = int(round((M * (M @ M)).sum() / 6))
    return out
def totals(path):
    return {int(a): int(b) for a, b in (line.split()[:2] for line in open(path) if line.strip())}
rng = random.Random(27)
for tag, pkgname in [('A', 'srg1053_526_262_263.g6'), ('B', 'srg1053_526_262_263_b.g6')]:
    C = read_conference(os.path.join(GRAPHS, f'conference1054_{tag}.txt'))
    g = ig.Graph.Adjacency(descendant(C, 0).tolist(), mode='undirected')
    print(f'{tag}: |Aut| (bliss) = {g.count_automorphisms()}', flush=True)
    for neg, suf in [(False, '.plus.txt'), (True, '.minus.txt')]:
        tot = totals(os.path.join(PKG, pkgname + suf))
        for x in [0] + rng.sample(range(1, 1054), 2):
            G = descendant(C, x, neg); Lx = Lrow(G); keep = [i for i in range(1054) if i != x]
            yi = rng.randrange(1053); y = keep[yi]
            Gy = descendant(C, y, neg); keepy = [i for i in range(1054) if i != y]
            N = np.nonzero(Gy[keepy.index(x)])[0]; M = Gy[np.ix_(N, N)].astype(np.float64)
            Lyx = int(round((M * (M @ M)).sum() / 6))
            print(f'  {"-C" if neg else "+C"} root {x}: four-clique total {Lx.sum() // 4} (package {tot[x]}), '
                  f'match {Lx.sum() // 4 == tot[x]}; L(x,y) = L(y,x): {Lx[yi] == Lyx}', flush=True)
