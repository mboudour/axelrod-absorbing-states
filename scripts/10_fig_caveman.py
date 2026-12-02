"""Figure of the caveman rewiring experiment (cluster-bootstrap bands)."""
import os, json, numpy as np, matplotlib
from _paths import RES, FIG
matplotlib.use('Agg')
import matplotlib.pyplot as plt
plt.rcParams.update({'font.size': 9, 'axes.spines.top': False, 'axes.spines.right': False,
                     'axes.edgecolor': '#666666', 'axes.labelcolor': '#222222',
                     'xtick.color': '#444444', 'ytick.color': '#444444', 'font.family': 'serif'})
qs = [5, 10, 15, 20, 30]
cols = ['#84b9f3', '#519ced', '#2370cd', '#1757ac', '#0e3d7e']
marks = ['o', 's', '^', 'D', 'v']
ps = ['0.0', '0.01', '0.02', '0.05', '0.1', '0.2', '0.5', '1.0']
xs = np.arange(len(ps))
rng = np.random.default_rng(1)
def stat(rows, key, cond=None):
    rows = [r for r in rows if cond is None or cond(r)]
    if not rows: return np.nan, np.nan, np.nan
    net = np.repeat(np.arange(5), 100)[:len(rows)] if len(rows) == 500 else None
    vals = np.array([float(r[key]) for r in rows])
    m = vals.mean()
    # cluster bootstrap over the five networks (100 runs each, in order)
    if len(rows) == 500:
        groups = [vals[i*100:(i+1)*100] for i in range(5)]
        bs = [np.concatenate([groups[j] for j in rng.integers(5, size=5)]).mean() for _ in range(2000)]
    else:
        bs = [rng.choice(vals, len(vals)).mean() for _ in range(2000)]
    return m, *np.percentile(bs, [2.5, 97.5])
panels = [('ndom', None, 'Mean number of cultural regions', '(a)'),
          ('consensus', None, 'Share of runs ending in consensus', '(b)'),
          ('within', lambda r: not r['consensus'], 'Share of regions inside a single cave', '(c)'),
          ('bridge_boundary', None, 'Share of inter-cave ties that are boundary ties', '(d)')]
fig, axs = plt.subplots(2, 2, figsize=(7.2, 5.6))
summary = {}
for ax, (key, cond, lab, tag) in zip(axs.flat, panels):
    for q, c, mk in zip(qs, cols, marks):
        R = json.load(open(os.path.join(RES, f'caveman_F5_q{q}.json')))
        S = [stat(R[p], key, cond) for p in ps]
        m = np.array([s[0] for s in S]); lo = np.array([s[1] for s in S]); hi = np.array([s[2] for s in S])
        ax.fill_between(xs, lo, hi, color=c, alpha=0.18, lw=0)
        ax.plot(xs, m, color=c, lw=2, marker=mk, ms=5, mec='white', mew=0.8, label=f'$q={q}$')
        summary.setdefault(key, {})[q] = [round(float(v), 3) for v in m]
    ax.set_xticks(xs); ax.set_xticklabels(['0', '.01', '.02', '.05', '.1', '.2', '.5', '1'])
    ax.set_xlabel('Rewiring probability $p$')
    ax.set_title(f'{tag} {lab}', fontsize=9, loc='left')
    ax.grid(axis='y', color='#e5e5e5', lw=0.6); ax.set_axisbelow(True)
axs[0, 0].legend(frameon=False, fontsize=8, ncol=1)
fig.tight_layout()
fig.savefig(os.path.join(FIG, 'caveman_sweep.pdf')); fig.savefig(os.path.join(FIG, 'caveman_sweep.png'), dpi=150)
json.dump(summary, open(os.path.join(RES, 'caveman_summary.json'), 'w'), indent=1)
print(json.dumps(summary))
