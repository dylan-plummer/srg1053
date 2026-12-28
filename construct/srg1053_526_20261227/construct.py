"""Two conference graphs on 1053 vertices. Run with Python 3 and NumPy."""
from itertools import combinations, product
from pathlib import Path
import numpy as np

HERE = Path(__file__).resolve().parent
LINES = [
    (0, 1, 8,11), (0, 6, 2,10), (7, 0, 9, 3), (5, 0,12, 4),
    (1, 2, 9,12), (3, 1,10, 4), (1, 5, 7, 6), (3, 2, 8, 5),
    (2, 7, 4,11), (6, 3,11,12), (4, 8, 6, 9), (5, 9,11,10),
    (10,7,12, 8)]
V = np.array(list(product(range(3), repeat=4)), dtype=np.int64)
D = np.array([1,-1,1,-1])
H = np.array([2,-1,-1])
FILES = ['srg1053_526_262_263.g6', 'srg1053_526_262_263_b.g6']

def leg(i,j):
    return 1 if (i-j)%13 in {1,3,4,9,10,12} else -1

def seed():
    a,b,c,d = np.eye(4,dtype=np.int64)
    def E(x,y):
        return [-x,x+y,x-y]
    R = np.array([-c,*E(b+c,d),*(-a+d+t*c for t in range(3)),*E(b,d)])
    M = np.kron(np.eye(2,dtype=np.int64),np.array([[0,1],[1,1]]))
    return np.array([R@np.linalg.matrix_power(M,t)%3 for t in range(4)]), np.array([1]*7+[-1]*3)

def alternate():
    words = """
    0002 0021 0022 0220 2001 2102 2111 1221 1211 1112
    2211 2002 0121 2220 0201 0010 1011 1200 2110 1212
    2210 0200 1020 2012 1102 2020 2120 0120 2200 0222
    2021 2212 0221 1202 0101 1111 2202 0122 1022 2000
    """
    R = np.array([list(map(int,w)) for w in words.split()]).reshape(4,10,4)
    return R, np.array([-1]*3+[1]*7)

def build(R, signs):
    # Verify the exact finite input conditions.
    assert len(np.unique(np.concatenate([R,-R]).reshape(-1,4)%3,axis=0)) == 80
    assert R.any(2).all()
    assert signs.sum() == 4
    for T in R:
        assert not (T.T@signs%3).any()
        for U in R:
            assert not (T.T@(signs[:,None]*U)%3).any()
    C = np.zeros((13,81,13,81),dtype=np.int64)
    seen = set()
    times = np.zeros(13,dtype=int)
    balance = np.zeros(13,dtype=int)
    for line in LINES:
        forms = []
        for j,i in enumerate(line):
            om = [v for v in line if v!=i]
            assert D[j] == -np.prod([leg(x,y) for x,y in combinations(om,2)])
            forms.append(V@R[times[i]].T%3)
            times[i] += 1
            balance[i] += D[j]
            f = forms[-1]
            C[i,:,i,:] -= D[j]*(H[(f[:,None]-f)%3]@signs)
        for j,k in combinations(range(4),2):
            i,l = line[j],line[k]
            assert frozenset([i,l]) not in seen
            seen.add(frozenset([i,l]))
            Y = (forms[j][:,None]-forms[k]+1)%3
            C[i,:,l,:] = leg(i,l)*(1-2*(H[Y]@signs))
            C[l,:,i,:] = C[i,:,l,:].T
    assert (times==4).all() and not balance.any() and len(seen)==78
    C = C.reshape(1053,1053)
    I = np.eye(1053,dtype=int)
    assert np.array_equal(abs(C),9*(1-I))
    S = C//9
    assert not S.sum(1).any() and np.array_equal(S.T,S)
    A = (1-I-S)//2
    # All entries of these products and their targets are exact in binary64.
    assert np.array_equal(S.astype(float)@S.astype(float),1053*I-1)
    assert np.array_equal(A.astype(float)@A.astype(float),263*I-A+263)
    return A

def graph6(A):
    n = len(A)
    assert 63 <= n < 258048
    header = bytes([126,63+(n>>12),63+((n>>6)&63),63+(n&63)])
    i,j = np.tril_indices(n,-1)
    bits = np.pad(A[i,j],(0,(-len(i))%6))
    data = bits.reshape(-1,6)@np.array([32,16,8,4,2,1])
    return header+bytes((data+63).astype(np.uint8))+b'\n'

def conference(A):
    n=len(A)
    C=np.ones((n+1,n+1),dtype=int)
    np.fill_diagonal(C,0)
    C[1:,1:]-=2*A
    return b''.join(row.tobytes()+b'\n' for row in np.array([48,43,45],dtype='u1')[C])

if __name__=='__main__':
    if not __debug__:
        raise RuntimeError('Run with assertions enabled')
    for filename,method in zip(FILES,[seed,alternate]):
        A = build(*method())
        print(filename, 'edges', A.sum()//2)
        (HERE/filename).write_bytes(graph6(A))
        (HERE/filename.replace('srg1053_526_262_263','conference1054').replace('.g6','.txt')).write_bytes(conference(A))
