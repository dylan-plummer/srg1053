"""Certificate for Theorem 1.2 (the argument of Section 4): for the conference matrices C_A, C_B of order 1054
(border = point 0), with L_C(x,y) = number of 4-cliques of the descendant G_x through y:
  (1) the border graph G_0 of each input has a discrete label partition: label y by L(0,y), then append the sorted
      multiset of the labels of its neighbors; all 1053 refined labels are distinct;
  (2) every root x = 1..1053 of A (resp. B) has a y with L(x,y) not in {L_A(0,.)} (resp. {L_B(0,.)});
  (3) every root x = 0..1053 of B has a y with L_B(x,y) not in {L_A(0,.)};
  (4) each border graph has at least two singleton labels.
Writes the witnesses to cert_descendants.json. Exact: counts are integers < 2^24 computed in float64 BLAS."""
import json, os, sys, time
import numpy as np
from common1053 import read_conference, GRAPHS

def descendant(C, x):
    D = np.where(C[x] == 0, 1, C[x]); T = (D[:, None] * C * D[None, :])
    keep = np.r_[0:x, x + 1:len(C)]
    return (T[np.ix_(keep, keep)] == -1).astype(np.float64), keep

def L_at(G, v):                     # triangles in the neighborhood of v
    N = np.flatnonzero(G[v]); A = G[np.ix_(N, N)]
    return int(round(np.einsum('ij,ij->', A @ A, A) / 6))

def border_labels(C):
    G, keep = descendant(C, 0)
    lab = np.array([L_at(G, v) for v in range(len(G))])
    refined = [(int(lab[v]),) + tuple(sorted(int(u) for u in lab[np.flatnonzero(G[v])])) for v in range(len(G))]
    vals, cnt = np.unique(lab, return_counts=True)
    single = [int(keep[v]) for v in range(len(G)) if cnt[np.searchsorted(vals, lab[v])] == 1]
    return {int(keep[v]): int(lab[v]) for v in range(len(G))}, len(set(refined)), single

def witness(C, x, ref):
    G, keep = descendant(C, x)
    for v in range(len(G)):
        val = L_at(G, v)
        if val not in ref: return int(keep[v]), val
    return None

if __name__ == '__main__':
    t0 = time.time(); Cs = {k: read_conference(os.path.join(GRAPHS, f'conference1054_{k}.txt')) for k in 'AB'}
    out, ok = {}, True
    ref = {}
    for k, C in Cs.items():
        lab, nref, single = border_labels(C); ref[k] = set(lab.values())
        print(f'{k}: L(0,y) in [{min(lab.values())}, {max(lab.values())}], {len(ref[k])} values, '
              f'{len(single)} singletons, {nref} labels after one refinement ({time.time()-t0:.0f}s)', flush=True)
        ok &= (nref == 1053) and len(single) >= 2
        out[k] = {'border_L': lab, 'singletons': single, 'refined_distinct': nref}
    for name, k, refk, roots in (('A roots vs A border', 'A', 'A', range(1, 1054)), ('B roots vs B border', 'B', 'B', range(1, 1054)),
                                 ('B roots vs A border', 'B', 'A', range(0, 1054))):
        wit = {}
        for x in roots:
            w = witness(Cs[k], x, ref[refk])
            if w is None: ok = False; print('  NO WITNESS', name, x)
            else: wit[x] = w
        print(f'{name}: {len(wit)}/{len(roots)} roots excluded ({time.time()-t0:.0f}s)', flush=True)
        out[name] = wit
    json.dump(out, open(os.path.join(os.path.dirname(os.path.abspath(__file__)), 'cert_descendants.json'), 'w'))
    print('CERTIFICATE OK' if ok else 'CERTIFICATE FAILED'); sys.exit(0 if ok else 1)
