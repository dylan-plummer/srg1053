"""Export any descendant, retaining the increasing order of undeleted indices."""
import argparse
from pathlib import Path
import numpy as np
from construct import graph6

def descendant(file, root, sign):
    C = np.frombuffer(file.read_bytes().replace(b'\n',b''), dtype=np.uint8).reshape(1054,1054)
    C = (C==43).astype(np.int64) - (C==45).astype(np.int64)
    mask=np.arange(len(C))!=root
    t=C[root,mask]
    S=sign*C[np.ix_(mask,mask)]*np.outer(t,t)
    A=(1-np.eye(len(S),dtype=np.int64)-S)//2
    if not np.all(A.sum(axis=1)==526) or not np.array_equal(A,A.T):
        raise ValueError("bad descendant")
    return A

if __name__=='__main__':
    cli=argparse.ArgumentParser(description=__doc__)
    cli.add_argument('example',choices=('A','B'))
    cli.add_argument('root',type=int,help='0 through 1053 inclusive')
    cli.add_argument('destination',type=Path)
    cli.add_argument('--negative',action='store_true',help='take the complementary graph')
    args=cli.parse_args()
    if not 0<=args.root<=1053:
        cli.error('root must lie between 0 and 1053')
    name='conference1054'+('_b' if args.example=='B' else '')+'.txt'
    A=descendant(Path(__file__).resolve().with_name(name),args.root,-1 if args.negative else 1)
    with args.destination.open('xb') as f:
        f.write(graph6(A))
