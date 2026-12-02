"""Two 4-cliques joined by one edge: distribution of the number of domains reached by the dynamics (20,000 runs)."""
import os, sys, itertools, json, numpy as np, networkx as nx
from collections import Counter
from _paths import RES
from axsim import prepare, simulate, diagnose
G=nx.Graph(); G.add_edges_from(itertools.combinations(range(4),2)); G.add_edges_from(itertools.combinations(range(4,8),2)); G.add_edge(3,4)
P=prepare(G); H=P[0]
res={}
for F,q in [(3,2),(3,3),(3,4),(5,3)]:
    ks=Counter(); split=0; N=20000
    for r in range(N):
        s,t,ev,Q0=simulate(P,F,q,90000+r)
        d=diagnose(H,s); ks[d['ndom']]+=1
        dom=d['dom']
        if d['ndom']==2 and len({dom[x] for x in range(4)})==1 and len({dom[x] for x in range(4,8)})==1: split+=1
    res[f'F{F}q{q}']=dict(N=N,byk={int(k):v/N for k,v in sorted(ks.items())},split=split/N)
    print(F,q,{int(k):round(v/N,4) for k,v in sorted(ks.items())},'split',split/N)
json.dump(res,open(os.path.join(RES, 'two_cliques_sim.json'),'w'),indent=1)
