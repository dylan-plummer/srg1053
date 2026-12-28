"""Rebuild A and B from the text of the note and compare with the stored graphs entry for entry; check the finite
facts (design, sign balance, identity (1), condition (2), coverage, K_L^2 = 13 I); and check that random incidence
indexings at every point also give conference matrices (the family of Section 4)."""
import itertools, os, random
import numpy as np
from common1053 import *
pairs = {}
for L in LINES:
    for a, b in itertools.combinations(L, 2): pairs[frozenset((a, b))] = pairs.get(frozenset((a, b)), 0) + 1
assert len(pairs) == 78 and set(pairs.values()) == {1}
for p in range(13): assert sorted(DSIGN[L.index(p)] for L in LINES if p in L) == [-1, -1, 1, 1]
for L in LINES:
    for pos, i in enumerate(L):
        prod = 1
        for j, k in itertools.combinations([x for x in L if x != i], 2): prod *= lam(j, k)
        assert prod == -DSIGN[pos]
om = np.exp(2j * np.pi / 3)
for L in LINES:
    K = np.diag(np.array(DSIGN, dtype=complex))
    for a in range(4):
        for b in range(a + 1, 4): K[a, b] = 2 * lam(L[a], L[b]) * om; K[b, a] = np.conj(K[a, b])
    assert np.allclose(K @ K, 13 * np.eye(4))
print('plane: 2-(13,4,1) design; signs balanced at every point; identity (1); K_L^2 = 13 I on all 13 lines')
def proj(v):
    v = [int(a) % 3 for a in v]; f = next(a for a in v if a); return tuple((a * f) % 3 for a in v)
for tag, (R, s) in [('A', forms_A()), ('B', forms_B())]:
    assert s.sum() == 4
    for t in range(4):
        assert np.all((R[t].T @ s) % 3 == 0)
        for u in range(4): assert np.all((R[t].T @ np.diag(s) @ R[u]) % 3 == 0)
    assert len({proj(r) for t in range(4) for r in R[t]}) == 40
    S = build_S(R, s); N = len(S)
    ok = np.all(np.abs(S[~np.eye(N, dtype=bool)]) == 1) and np.array_equal(S.astype(float) @ S.astype(float), 1053 * np.eye(N) - np.ones((N, N)))
    A = (1 - np.eye(N, dtype=np.int64) - S) // 2
    same = np.array_equal(A, read_g6(os.path.join(GRAPHS, f'srg1053_526_262_263_{tag}.g6')))
    print(f'{tag}: condition (2) and coverage hold; S^2 = 1053 I - J with +-1 entries: {ok}; equals stored graph {tag}: {same}')
rng = random.Random(1053)
R, s = forms_A()
for trial in range(5):
    tidx = {}
    for p in range(13):
        inc = [li for li, L in enumerate(LINES) if p in L]; perm = list(range(4)); rng.shuffle(perm)
        for t, li in zip(perm, inc): tidx[(p, li)] = t
    S = build_S(R, s, tidx)
    ok = np.all(np.abs(S[~np.eye(1053, dtype=bool)]) == 1) and np.array_equal(S.astype(float) @ S.astype(float), 1053 * np.eye(1053) - np.ones((1053, 1053)))
    print(f'random incidence indexing {trial}: conference identity with +-1 entries: {ok}')
