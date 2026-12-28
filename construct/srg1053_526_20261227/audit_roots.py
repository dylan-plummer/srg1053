"""Check nonzero root examples against C++ totals by direct neighborhood products."""
from export import descendant
from invariants import invariants
from pathlib import Path
import numpy as np
import networkx as nx

if __name__ == '__main__':
    if not __debug__: raise RuntimeError("Run with assertions enabled")
    path = Path(__file__).resolve().parent
    for root, sign, suffix in [(394,-1,''),(1053,1,'_b')]:
        name='srg1053_526_262_263'+suffix+'.g6'
        file=path/('conference1054'+suffix+'.txt')
        A=descendant(file,root,sign)
        A0=nx.to_numpy_array(nx.from_graph6_bytes((path/name).read_bytes().strip()),dtype=int)
        # Work in binary adjacency, switching across the neighbors of the root.
        W=np.zeros((1054,1054),dtype=int)
        W[1:,1:]=A0
        D=W^W[[root],:]^W[:,[root]]
        if sign<0:D^=1-np.eye(1054,dtype=int)
        mask=np.arange(1054)!=root
        assert np.array_equal(A,D[np.ix_(mask,mask)])
        print(file.name, 'root',root,'sign',sign,flush=True)
        N=[sum(1<<int(j) for j in np.flatnonzero(row)) for row in A]
        assert all(r.bit_count()==526 for r in N)
        assert all((r&N[j]).bit_count()==263-((r>>j)&1)
                   for i,r in enumerate(N) for j in range(i))
        p=invariants(A,sign<0)
        totals=path/(name+('.plus.txt' if sign==1 else '.minus.txt'))
        row=totals.read_text().splitlines()[root]
        assert list(map(int,row.split()))==[root,sum(p)//4]
        print('switching, SRG identity and four-clique total verified',flush=True)
