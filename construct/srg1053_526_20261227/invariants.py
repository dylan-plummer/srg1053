"""Vertex four-clique statistics and an optional automorphism check."""
from pathlib import Path
import numpy as np
import networkx as nx
import igraph as ig

def invariants(A,comp):
    # Triangles in each open neighborhood. All entries of a float32
    # dot product are sums of at most 526 zeros and ones.
    T=[]
    for v in range(len(A)):
        x=np.flatnonzero(A[v])
        D=A[np.ix_(x,x)].astype(np.float32)
        n=int(np.sum((D@D)*D,dtype=np.float64))
        assert n%6==0
        T.append(n//6)
    assert sum(T)%4==0
    print('complement' if comp else 'graph', 'K4',sum(T)//4,'local min, max, distinct',
          min(T),max(T),len(set(T)),flush=True)
    return tuple(sorted(T))

if __name__=='__main__':
    data=[]
    for file in sorted(Path(__file__).resolve().parent.glob('srg*.g6')):
        print(file.name,flush=True)
        A=nx.to_numpy_array(nx.from_graph6_bytes(file.read_bytes().strip()),dtype=int)
        G=ig.Graph.Adjacency(A.tolist(),'undirected')
        print('igraph',ig.__version__,'automorphism group order',G.count_automorphisms(sh='flm'),flush=True)
        data.append(invariants(A,False))
        data.append(invariants(1-np.eye(len(A),dtype=int)-A,True))
    print('distinct four-clique profiles',len(set(data)))
