"""Population crosscutting (Rae-Taylor) in stable states of the caveman experiment, relative to the initial configurations."""
import os, json, numpy as np, matplotlib
from _paths import RES, FIG
matplotlib.use('Agg')
import matplotlib.pyplot as plt
plt.rcParams.update({'font.size': 9, 'axes.spines.top': False, 'axes.spines.right': False,
                     'axes.edgecolor': '#666666', 'font.family': 'serif'})
qs = [5, 10, 15, 20, 30]; cols = ['#84b9f3', '#519ced', '#2370cd', '#1757ac', '#0e3d7e']; marks = ['o', 's', '^', 'D', 'v']
ps = ['0.0', '0.01', '0.02', '0.05', '0.1', '0.2', '0.5', '1.0']; xs = np.arange(len(ps)); rng = np.random.default_rng(2)
fig, ax = plt.subplots(figsize=(4.6, 3.3)); out = {}
for q, c, mk in zip(qs, cols, marks):
    R = json.load(open(os.path.join(RES, f'caveman_F5_q{q}.json')))
    m, lo, hi = [], [], []
    for p in ps:
        rows = R[p]
        num = np.array([r['xc_pop'] for r in rows]); den = np.array([r['xc_pop0'] for r in rows])
        m.append(num.mean() / den.mean())
        g = [(num[i*100:(i+1)*100], den[i*100:(i+1)*100]) for i in range(5)]
        bs = []
        for _ in range(2000):
            idx = rng.integers(5, size=5)
            bs.append(np.concatenate([g[j][0] for j in idx]).mean() / np.concatenate([g[j][1] for j in idx]).mean())
        lo.append(np.percentile(bs, 2.5)); hi.append(np.percentile(bs, 97.5))
    out[q] = [round(v, 3) for v in m]
    ax.fill_between(xs, lo, hi, color=c, alpha=0.18, lw=0)
    ax.plot(xs, m, color=c, lw=2, marker=mk, ms=5, mec='white', mew=0.8, label=f'$q={q}$')
ax.set_xticks(xs); ax.set_xticklabels(['0', '.01', '.02', '.05', '.1', '.2', '.5', '1'])
ax.set_xlabel('Rewiring probability $p$'); ax.set_ylabel('Population crosscutting, stable / initial')
ax.set_ylim(-0.02, 1.02); ax.grid(axis='y', color='#e5e5e5', lw=0.6); ax.set_axisbelow(True)
ax.legend(frameon=False, fontsize=8, loc='upper right')
fig.tight_layout()
fig.savefig(os.path.join(FIG, 'crosscut.pdf')); fig.savefig(os.path.join(FIG, 'crosscut.png'), dpi=150)
json.dump(out, open(os.path.join(RES, 'crosscut_summary.json'), 'w'))
print(out)
