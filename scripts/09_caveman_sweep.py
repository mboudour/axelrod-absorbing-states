"""Rewired connected caveman graphs (20 caves of 6): stable states of the Axelrod model.
Usage: python 09_caveman_sweep.py F q runs   (F=5, q in {2,5,10,15,20,30}, runs=100).
Also records Rae-Taylor crosscutting over all pairs (xc_pop) and over edges (xc_edge), final and initial."""
import os, sys, json, time, numpy as np, networkx as nx
from _paths import RES
from axsim import prepare, simulate, diagnose

def rewired_caveman(l, s, p, seed):
    rng = np.random.default_rng(seed)
    G = nx.connected_caveman_graph(l, s)
    cave = {x: x // s for x in G}
    edges = list(G.edges())
    for u, v in edges:
        if rng.random() < p:
            w = int(rng.integers(G.number_of_nodes()))
            if w != u and not G.has_edge(u, w) and G.degree(v) > 1:
                G.remove_edge(u, v); G.add_edge(u, w)
                if not nx.is_connected(G):
                    G.remove_edge(u, w); G.add_edge(u, v)
    return G, cave

def xc(sig, pairs_u, pairs_v):
    """Rae-Taylor crosscutting averaged over feature pairs, on the given vertex pairs."""
    F = sig.shape[1]
    eq = sig[pairs_u] == sig[pairs_v]          # (npairs, F)
    vals = [float(np.mean(eq[:, f] ^ eq[:, g])) for f in range(F) for g in range(f + 1, F)]
    return float(np.mean(vals))

def run(l, s, F, q, ps, nets, runs):
    out = {}
    for p in ps:
        rows = []
        for g in range(nets):
            G, cave = rewired_caveman(l, s, p, 1000 + g)
            P = prepare(G); H = P[0]
            bridges = [(u, v) for u, v in H.edges() if cave[u] != cave[v]]
            omega = max(len(c) for c in nx.find_cliques(H))
            nn = H.number_of_nodes()
            iu, iv = np.triu_indices(nn, 1)
            eu_ = np.array([u for u, v in H.edges()]); ev_ = np.array([v for u, v in H.edges()])
            for r in range(runs):
                seed = 7000 + 100 * g + r
                sig0 = np.random.default_rng(seed).integers(0, q, size=(nn, F)).astype(np.int64)
                sig, t, ev, Q0 = simulate(P, F, q, seed)
                d = diagnose(H, sig)
                dom = d['dom']
                comps = {}
                for x in H: comps.setdefault(dom[x], set()).add(cave[x])
                within = sum(1 for c in comps.values() if len(c) == 1)
                per_cave = max(len({dom[x] for x in H if cave[x] == c}) for c in range(l))
                bb = sum(1 for u, v in bridges if dom[u] != dom[v])
                rows.append(dict(ndom=d['ndom'], ncul=d['ncul'], consensus=d['ndom'] == 1,
                                 within=within / d['ndom'], per_cave_max=per_cave,
                                 bridge_boundary=bb / max(1, len(bridges)), iota=d['iota'],
                                 r_dom=d['r_dom'], r_cul=d['r_cul'], r_f=d['r_f'], r_f_max=d['r_f_max'],
                                 split=d['split'], proper=d['quotient_proper'],
                                 qclique=d['quotient_clique'], omega=omega,
                                 nbridges=len(bridges), t=t, events=ev,
                                 xc_pop=xc(sig, iu, iv), xc_pop0=xc(sig0, iu, iv),
                                 xc_edge=xc(sig, eu_, ev_), xc_edge0=xc(sig0, eu_, ev_)))
        out[str(p)] = rows
        print(p, np.mean([r['ndom'] for r in rows]), np.mean([r['consensus'] for r in rows]), flush=True)
    return out

if __name__ == '__main__':
    F, q, runs = int(sys.argv[1]), int(sys.argv[2]), int(sys.argv[3])
    ps = [0.0, 0.01, 0.02, 0.05, 0.1, 0.2, 0.5, 1.0]
    t0 = time.time()
    res = run(20, 6, F, q, ps, 5, runs)
    json.dump(res, open(os.path.join(RES, f'caveman_F{F}_q{q}.json'), 'w'), default=float)
    print('time', time.time() - t0)
