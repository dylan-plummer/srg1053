"""Exact checks of the stored files: both graphs are srg(1053,526,262,263); both bordered matrices are symmetric
conference matrices of order 1054 (C^2 = 1053 I); each graph is the descendant of its matrix at border 0."""
import numpy as np
from common1053 import read_g6, read_conference, descendant, is_srg, GRAPHS
import os
for tag in 'AB':
    A = read_g6(os.path.join(GRAPHS, f'srg1053_526_262_263_{tag}.g6'))
    C = read_conference(os.path.join(GRAPHS, f'conference1054_{tag}.txt'))
    conf = C.shape == (1054, 1054) and np.array_equal(C, C.T) and np.all(np.diag(C) == 0) and \
           np.array_equal(C.astype(float) @ C.astype(float), 1053.0 * np.eye(1054))
    print(f'{tag}: {len(A)} vertices, {A.sum() // 2} edges, srg(1053,526,262,263): {is_srg(A, 526, 262, 263)}; '
          f'conference matrix of order 1054: {conf}; graph = descendant at border 0: {np.array_equal(descendant(C, 0), A)}')
