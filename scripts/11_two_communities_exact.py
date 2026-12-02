"""Two 4-cliques joined by one edge: exact counts of absorbing configurations by number of domains."""
import os, itertools, networkx as nx, json
from _paths import RES
from collections import Counter
def connected_partitions(G):
    nodes=list(G)
    def parts(seq):
        if not seq: yield []; return
        f=seq[0]
        for p in parts(seq[1:]):
            for i in range(len(p)):
                yield p[:i]+[[f]+p[i]]+p[i+1:]
            yield [[f]]+p
    for p in parts(nodes):
        if all(nx.is_connected(G.subgraph(b)) for b in p): yield p
def chrom_poly_count(H,q):
    nodes=list(H); cnt=0
    for col in itertools.product(range(q),repeat=len(nodes)):
        c=dict(zip(nodes,col))
        if all(c[u]!=c[v] for u,v in H.edges()): cnt+=1
    return cnt
G=nx.Graph(); G.add_edges_from(itertools.combinations(range(4),2)); G.add_edges_from(itertools.combinations(range(4,8),2)); G.add_edge(3,4)
comm={x:(0 if x<4 else 1) for x in G}
out={}
for F,q in [(3,2),(3,3),(3,4),(5,3)]:
    byk=Counter(); split=0; total=0
    for p in connected_partitions(G):
        blk={x:i for i,b in enumerate(p) for x in b}
        H=nx.Graph(); H.add_nodes_from(range(len(p)))
        H.add_edges_from((blk[u],blk[v]) for u,v in G.edges() if blk[u]!=blk[v])
        c=chrom_poly_count(H,q)**F
        byk[len(p)]+=c; total+=c
        if len(p)==2 and sorted(map(sorted,p))==[[0,1,2,3],[4,5,6,7]]: split=c
    out[f'F{F}q{q}']=dict(total=total,byk=dict(sorted(byk.items())),split=split,allconf=q**(8*F))
    print(F,q,total,dict(sorted(byk.items())),split,q**(8*F), total/q**(8*F))
json.dump(out,open(os.path.join(RES, 'two_cliques_example.json'),'w'),indent=1)
