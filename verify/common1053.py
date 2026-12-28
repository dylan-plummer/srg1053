"""Shared helpers for the independent checks (written from the text of the note; they do not import the package code)."""
import itertools, os
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__))
GRAPHS = os.path.join(HERE, '..', 'graphs')

def read_g6(path):
    line = open(path).read().strip()
    b = [c - 63 for c in line.encode()]
    n = (b[1] << 12) | (b[2] << 6) | b[3] if b[0] == 63 else b[0]
    body = np.array(b[4:] if b[0] == 63 else b[1:], dtype=np.uint8)
    bits = np.unpackbits((body << 2).reshape(-1, 1), axis=1)[:, :6].ravel()
    rows = np.concatenate([np.arange(j) for j in range(1, n)]); cols = np.concatenate([np.full(j, j) for j in range(1, n)])
    A = np.zeros((n, n), dtype=np.int64); A[rows, cols] = bits[:len(rows)]
    return A + A.T

def read_conference(path):
    return np.array([[{'0': 0, '+': 1, '-': -1}[ch] for ch in line.strip()] for line in open(path)], dtype=np.int64)

def descendant(C, x, negative=False):
    """Seidel switching at x (row x made positive), delete x; adjacency = -1 entries."""
    C = -C if negative else C
    D = np.where(C[x] == 0, 1, C[x]); T = D[:, None] * C * D[None, :]
    keep = np.array([i for i in range(len(C)) if i != x])
    return (T[np.ix_(keep, keep)] == -1).astype(np.int64)

def is_srg(A, k, lam, mu):
    n = len(A); I = np.eye(n); J = np.ones((n, n)); Af = A.astype(np.float64)
    return bool(np.array_equal(Af @ Af, k * I + lam * Af + mu * (J - I - Af)))

# ---- the construction, from the text of the note ----
SQ13 = {1, 3, 4, 9, 10, 12}
def lam(i, j):
    a = (i - j) % 13
    return 0 if a == 0 else (1 if a in SQ13 else -1)
LINES = [[int(ch, 13) for ch in L] for L in
         ['018b', '062a', '7093', '50c4', '129c', '31a4', '1576', '3285', '274b', '63bc', '4869', '59ba', 'a7c8']]
DSIGN = [1, -1, 1, -1]
X = np.array(list(itertools.product(range(3), repeat=4)))      # fibre vertex x: base-3 digits, first most significant

def forms_A():
    e = list(np.eye(4, dtype=int))
    E = lambda p, q: [(-p) % 3, (p + q) % 3, (p - q) % 3]
    R0 = np.array([(-e[2]) % 3] + E(e[1] + e[2], e[3]) + [(-e[0] + e[3] + t * e[2]) % 3 for t in range(3)] + E(e[1], e[3])) % 3
    s = np.array([1] * 7 + [-1] * 3)
    M = np.zeros((4, 4), int); M[:2, :2] = M[2:, 2:] = [[0, 1], [1, 1]]
    R = [R0]
    for _ in range(3): R.append((R[-1] @ M) % 3)
    return R, s

def forms_B():
    rows = ['0002 0021 0022 0220 2001 2102 2111 1221 1211 1112', '2211 2002 0121 2220 0201 0010 1011 1200 2110 1212',
            '2210 0200 1020 2012 1102 2020 2120 0120 2200 0222', '2021 2212 0221 1202 0101 1111 2202 0122 1022 2000']
    return [np.array([[int(c) for c in wd] for wd in r.split()]) for r in rows], np.array([-1, -1, -1] + [1] * 7)

def default_index():
    t = {}
    for p in range(13):
        for k, li in enumerate([li for li, L in enumerate(LINES) if p in L]): t[(p, li)] = k
    return t

def build_S(R, s, tidx=None):
    tidx = tidx or default_index()
    w = lambda Z: ((Z % 3) == 0).astype(np.int64) @ s
    S = np.zeros((1053, 1053), dtype=np.int64)
    for li, L in enumerate(LINES):
        for a in range(4):
            for b in range(a + 1, 4):
                i, j = L[a], L[b]
                Fi = (X @ R[tidx[(i, li)]].T) % 3; Fj = (X @ R[tidx[(j, li)]].T) % 3
                num = 3 - 2 * w(Fi[:, None, :] - Fj[None, :, :] + 1)
                assert np.all(num % 3 == 0)
                blk = lam(i, j) * (num // 3)
                S[81 * i:81 * i + 81, 81 * j:81 * j + 81] = blk; S[81 * j:81 * j + 81, 81 * i:81 * i + 81] = blk.T
    D = (X[:, None, :] - X[None, :, :]) % 3
    for p in range(13):
        tot = sum(DSIGN[L.index(p)] * w((D @ R[tidx[(p, li)]].T) % 3) for li, L in enumerate(LINES) if p in L)
        assert np.all(tot % 3 == 0)
        S[81 * p:81 * p + 81, 81 * p:81 * p + 81] = -(tot // 3)
    return S
