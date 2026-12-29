"""Section 5 check: the template over the three bases (pairs of K5, AG(2,3), PG(2,3)), with fibres F_3^4 (forms A)
and F_3^2 (Proposition 5.3 rule), under the printed linear-order phase and the cyclic phase on three-point lines.
Written from the text of the note; exact integer arithmetic. Prints S^2 == pN I - J and S 1 == 0 for each case."""
import itertools, sys
import numpy as np
from common1053 import forms_A, LINES as PG_LINES, lam as lam13, is_srg

def chi(a, q):                                   # quadratic character mod prime q
    a %= q
    return 0 if a == 0 else (1 if pow(a, (q - 1) // 2, q) == 1 else -1)

def base_pg():
    """PG(2,3) of Table 1: lines in table order, position signs +,-,+,-, Paley(13) signs."""
    d = {(i, li): [1, -1, 1, -1][L.index(i)] for li, L in enumerate(PG_LINES) for i in L}
    return 13, [list(L) for L in PG_LINES], (lambda i, j, li: lam13(i, j)), d

def base_k5():
    """Pairs of K5 on F5: lines (i, i+a), i = 0..4, a = 1, 2, in that order; signs +,- on the endpoints."""
    lines = [[i, (i + a) % 5] for i in range(5) for a in (1, 2)]
    d = {(L[0], li): 1 for li, L in enumerate(lines)}; d.update({(L[1], li): -1 for li, L in enumerate(lines)})
    return 5, lines, (lambda i, j, li: chi(i - j, 5)), d

def base_ag():
    """AG(2,3): points lexicographic on F3^2 (index 3a+b); for u = (1,0),(0,1),(1,1),(1,2) the levels u.x = 0,1,2,
    points sorted within a line; edge sign sigma = +1 on the first two parallel classes, -1 on the others;
    lambda_ij = sigma on the line and d_iL = -sigma throughout the line."""
    pts = list(itertools.product(range(3), repeat=2)); U = [(1, 0), (0, 1), (1, 1), (1, 2)]
    lines, sig = [], []
    for ui, u in enumerate(U):
        for c in range(3):
            lines.append(sorted(3 * x[0] + x[1] for x in pts if (u[0] * x[0] + u[1] * x[1]) % 3 == c))
            sig.append(1 if ui < 2 else -1)
    d = {(i, li): -sig[li] for li, L in enumerate(lines) for i in L}
    return 9, lines, (lambda i, j, li: sig[li]), d

def incidence_index(p, lines):
    """t(i, L): number the lines through each point in the order they are listed."""
    t = {}
    for i in range(p):
        for k, li in enumerate([li for li, L in enumerate(lines) if i in L]): t[(i, li)] = k
    return t

def shift(a, b, k, rule):
    """phase shift for positions a < b on a line of size k: printed rule 1; cyclic rule (b - a) mod 3 on triples."""
    return (b - a) % 3 if (rule == 'cyclic' and k == 3) else 1

def build_large(p, lines, lamf, d, rule):
    R, s = forms_A(); X = np.array(list(itertools.product(range(3), repeat=4))); N = 81
    t = incidence_index(p, lines); w = lambda Z: ((Z % 3) == 0).astype(np.int64) @ s
    S = np.zeros((p * N, p * N), dtype=np.int64)
    for li, L in enumerate(lines):
        for a, b in itertools.combinations(range(len(L)), 2):
            i, j = L[a], L[b]; c = shift(a, b, len(L), rule)
            Fi = (X @ R[t[(i, li)]].T) % 3; Fj = (X @ R[t[(j, li)]].T) % 3
            num = 3 - 2 * w(Fi[:, None, :] - Fj[None, :, :] + c); assert np.all(num % 3 == 0)
            blk = lamf(i, j, li) * (num // 3)
            S[N * i:N * i + N, N * j:N * j + N] = blk; S[N * j:N * j + N, N * i:N * i + N] = blk.T
    D = (X[:, None, :] - X[None, :, :]) % 3
    for i in range(p):
        tot = sum(d[(i, li)] * w((D @ R[t[(i, li)]].T) % 3) for li, L in enumerate(lines) if i in L)
        assert np.all(tot % 3 == 0); S[N * i:N * i + N, N * i:N * i + N] = -(tot // 3)
    return S

def build_small(p, lines, lamf, d, rule):
    U = [(1, 0), (0, 1), (1, 1), (1, 2)]; X = list(itertools.product(range(3), repeat=2)); N = 9
    t = incidence_index(p, lines); dot = lambda u, x: (u[0] * x[0] + u[1] * x[1]) % 3
    S = np.zeros((p * N, p * N), dtype=np.int64)
    for li, L in enumerate(lines):
        for a, b in itertools.combinations(range(len(L)), 2):
            i, j = L[a], L[b]; ui, uj = U[t[(i, li)]], U[t[(j, li)]]
            target = (a - b) % 3 if (rule == 'cyclic' and len(L) == 3) else 2
            for xa, x in enumerate(X):
                for ya, y in enumerate(X):
                    v = lamf(i, j, li) * (1 if (dot(ui, x) - dot(uj, y)) % 3 == target else -1)
                    S[N * i + xa, N * j + ya] = S[N * j + ya, N * i + xa] = v
    for i in range(p):
        for xa, x in enumerate(X):
            for ya, y in enumerate(X):
                if xa == ya: continue
                z = ((x[0] - y[0]) % 3, (x[1] - y[1]) % 3)
                Ls = [li for li, L in enumerate(lines) if i in L and dot(U[t[(i, li)]], z) == 0]; assert len(Ls) == 1
                S[N * i + xa, N * i + ya] = d[(i, Ls[0])]
    return S

def check(S):
    n = len(S); S2 = S @ S; one = np.ones(n, dtype=np.int64)
    ok = bool(np.array_equal(S, S.T) and np.all(np.diag(S) == 0) and np.all(np.abs(S[~np.eye(n, dtype=bool)]) == 1)
              and np.all(S @ one == 0) and np.array_equal(S2, n * np.eye(n, dtype=np.int64) - 1))
    bad = None if ok else int(S2[0, N_first_other(n)])
    return ok, bad

def N_first_other(n):        # first vertex of fibre 1 (entry quoted in the audit)
    return {45: 9, 81: 9, 117: 9, 405: 81, 729: 81, 1053: 81}[n]

if __name__ == '__main__':
    allok = True
    for name, base in [('pairs of K5', base_k5), ('AG(2,3)', base_ag), ('PG(2,3)', base_pg)]:
        p, lines, lamf, d = base()
        Lam = np.array([[0 if i == j else next(lamf(i, j, li) for li, L in enumerate(lines) if i in L and j in L)
                         for j in range(p)] for i in range(p)])
        bok = np.array_equal(Lam, Lam.T) and np.all(Lam.sum(1) == 0) and np.array_equal(Lam @ Lam, p * np.eye(p, dtype=int) - 1)
        dok = all(sum(d[(i, li)] for li, L in enumerate(lines) if i in L) == 0 for i in range(p))
        print(f'{name}: p={p}, {len(lines)} lines; base Lambda^2 = pI-J: {bok}; position signs balanced: {dok}')
        for rule in ('printed', 'cyclic'):
            for fib, build in (('F3^4', build_large), ('F3^2', build_small)):
                S = build(p, lines, lamf, d, rule); ok, bad = check(S)
                expect = (rule == 'cyclic' or name != 'AG(2,3)')
                msg = 'conference' if ok else f'FAILS ((S^2)[0,{N_first_other(len(S))}] = {bad}, should be -1)'
                if ok:
                    A = ((np.ones_like(S) - np.eye(len(S), dtype=np.int64) - S) // 2)
                    n = len(S); msg += f'; srg({n},{(n-1)//2},{(n-5)//4},{(n-1)//4}): {is_srg(A, (n-1)//2, (n-5)//4, (n-1)//4)}'
                print(f'  rule={rule:7s} fibres {fib}: order {len(S)+1}: {msg}')
                allok &= (ok == expect)
    print('ALL AS EXPECTED' if allok else 'UNEXPECTED RESULT'); sys.exit(0 if allok else 1)
