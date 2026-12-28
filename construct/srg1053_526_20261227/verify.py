"""Graph6 audit with no imports from construct.py. Requires Python 3.10+ and NetworkX."""
from collections import Counter
from pathlib import Path
import hashlib
from itertools import product
import networkx as nx

def check(file):
    raw=file.read_bytes()
    assert raw.endswith(b'\n') and raw.count(b'\n') == 1
    g=nx.from_graph6_bytes(raw.strip())
    assert nx.number_of_selfloops(g)==0 and not g.is_directed()
    assert set(g)==set(range(1053)) and g.number_of_edges()==276939
    N=[sum(1<<v for v in g[u]) for u in range(1053)]
    assert {row.bit_count() for row in N}=={526}
    pairs=Counter()
    for i,r in enumerate(N):
        for j in range(i):
            a=(r>>j)&1
            assert a == ((N[j]>>i)&1)
            b=(r&N[j]).bit_count()
            assert b==263-a
            pairs[a,b]+=1
    assert pairs=={(1,262):276939,(0,263):276939}
    # In the conference matrix, the infinity row sees all +1 entries
    # except on its diagonal. Use negative neighborhoods from the graph.
    # Distinct ordinary rows differ by 526 signs off the two diagonals.
    for i,r in enumerate(N):
        for j in range(i):
            assert ((r^N[j]) & ~((1<<i)|(1<<j))).bit_count()==526
    name=file.name.replace('srg1053_526_262_263','conference1054').replace('.g6','.txt')
    rows=file.with_name(name).read_text('ascii').splitlines()
    assert len(rows)==1054 and rows[0]=='0'+'+'*1053
    for i,r in enumerate(N):
        assert rows[i+1]=='+'+''.join('0' if i==j else '-' if (r>>j)&1 else '+'
                                      for j in range(1053))
    print(file.name,hashlib.sha256(raw).hexdigest())
    print('1053 vertices, 276939 edges, all degrees 526')
    print('pairs by (adjacency, common neighbors)',dict(sorted(pairs.items())))
    print('bordered conference matrix verified, order 1054')
    return N

def direct():
    # Reconstruct the first file from the proof using only ternary evaluations.
    # R rows listed as signed linear forms. The rotation acts on the arguments.
    lines = ['018b','062a','7093','50c4','129c','31a4','1576','3285',
             '274b','63bc','4869','59ba','a7c8']
    def values(x):
        a,b,c,d=x
        return (-c,-b-c,b+c+d,b+c-d,d-a,d-a+c,d-a-c,-b,b+d,b-d)
    def table(x):
        rows=[]
        for _ in range(4):
            a,b,c,d=x
            rows.append(tuple(v%3 for v in values(x)))
            x=(b,(a+b)%3,d,(c+d)%3)
        return rows
    def score(x,y,z):
        return sum(int((r-s+z)%3==0)*(1 if j<7 else -1)
                   for j,(r,s) in enumerate(zip(x,y)))
    words=[table(x) for x in product(range(3),repeat=4)]
    use=[[] for i in range(13)]
    pair={}
    for line in lines:
        t=[int(d,16) for d in line]
        for j,i in enumerate(t):
            use[i].append(1 if j%2==0 else -1)
            for k in t[j+1:]:
                pair[i,k]=(len(use[i])-1,len(use[k]))
    out=[0]*1053
    squares={x*x%13 for x in range(1,13)}
    def join(i,x,j,y):
        u=81*i+x
        v=81*j+y
        out[u]|=1<<v
        out[v]|=1<<u
    for (i,j),(a,b) in pair.items():
        for x in range(81):
            for y in range(81):
                c=score(words[x][a],words[y][b],1)
                assert c in (0,3)
                if (c==3)==((i-j)%13 in squares):
                    join(i,x,j,y)
    for i in range(13):
        for x in range(81):
            for y in range(x):
                total=sum(z*score(r,s,0) for z,r,s in zip(use[i],words[x],words[y]))
                assert abs(total)==3
                if total>0:join(i,x,i,y)
    return out

if __name__=='__main__':
    if not __debug__:raise RuntimeError('Run with assertions enabled')
    path=Path(__file__).resolve().parent
    A=check(path/'srg1053_526_262_263.g6')
    B=check(path/'srg1053_526_262_263_b.g6')
    assert A==direct()
    print('independent construction equals graph A entry for entry')
