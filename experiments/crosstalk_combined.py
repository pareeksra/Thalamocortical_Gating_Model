"""crosstalk_combined.py -- step 15 (2026-12-08): how much channel cross-talk, at all three stages at once,
does MD gating tolerate?

The model assumes channel-specific wiring: MD_k -> VIP_k -> SOM_k -> branch k. specificity_test.py varied
one stage at a time (canonical model): MD -> VIP spill-over q 0.625 (4/5 gated), VIP -> SOM 7.5%,
SOM -> dendrite 20% tolerated. Real wiring would leak at every stage. Here all three leak together, at
levels from channel-specific to uniform (no channel structure), with specificity_test.measure (gating
over 8 x 3 s, frozen selectivity S as Yang Fig. 5, learning A then B and the 10-Hz recall S_learn,
retention), 10 seeds each.

  level        MD->VIP q  VIP->SOM cross  SOM->dend cross
  specific     0.5        0               0
  low          0.55       0.0375          0.05
  mid          0.625      0.075           0.1
  high         0.75       0.15            0.2
  very_high    0.875      0.3             0.3
  uniform      1.0        0.6             0.5

Prediction (written before running): leaks compound, so the combined tolerance is narrower than each
stage alone: 'low' gates in every seed, 'mid' is marginal, 'high' and above fail (S_learn < 0.5).

Result (2026-12-09, PLAN_robustness step 15): gated 10 / 8 / 5 / 2 / 0 / 0 of 10, S_learn 0.94 / 0.79 /
0.59 / 0.36 / 0.02 / 0.25 from specific to uniform. Holds except 'low' (8/10, not 10/10). 'uniform' (VIP->SOM
0.6 to both channels) is random wiring at the density measured in slices (docs/reports/LIT_md_vip_wiring.md):
no gating.
Correction (step 16 smoke test): from q 0.75 the MD -> VIP drive, held constant in total, falls below VIP
threshold (VIP 33 -> 0.4 Hz), so those levels fail by both branches staying closed, not by cross-talk.

Run:     <py> -I experiments/crosstalk_combined.py run [n_workers]
Analyse: <py> -I experiments/crosstalk_combined.py analyse | plot
Out:     results/current/crosstalk_combined.json, figures/crosstalk_combined.png
"""
import os, sys, json
import numpy as np
from concurrent.futures import ProcessPoolExecutor, as_completed
PROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path[:0] = [os.path.join(PROOT, 'model'), PROOT, os.path.join(PROOT, 'experiments')]
OUT = os.path.join(PROOT, 'results', 'current', 'crosstalk_combined.json')
LEVELS = {'specific': (0.5, 0.0, 0.0), 'low': (0.55, 0.0375, 0.05), 'mid': (0.625, 0.075, 0.1),
          'high': (0.75, 0.15, 0.2), 'very_high': (0.875, 0.3, 0.3), 'uniform': (1.0, 0.6, 0.5)}
SEEDS = list(range(42, 52))


def job(level, seed):
    from specificity_test import measure
    q, v, s = LEVELS[level]
    r = measure(dict(md_vip_frac=q, p_vip2som_cross=v, som2dend_cross=s, vip2som_scale=0.25), seed)
    return dict(r, level=level)


def run(nw):
    done = json.load(open(OUT)) if os.path.exists(OUT) else {}
    J = [(l, s) for l in LEVELS for s in SEEDS if f'{l}_{s}' not in done]
    print(len(J), 'jobs', flush=True)
    with ProcessPoolExecutor(nw, max_tasks_per_child=1) as ex:
        fs = {ex.submit(job, *j): j for j in J}
        for fu in as_completed(fs):
            j = fs[fu]
            try:
                r = fu.result()
            except Exception as e:
                print(j, 'ERROR', repr(e), flush=True); continue
            done[f'{j[0]}_{j[1]}'] = r; json.dump(done, open(OUT, 'w'))
    print('done', flush=True)


def analyse():
    d = json.load(open(OUT))
    print('level      (q, VIP->SOM, SOM->dend) | gated | free  inh   | S      | S_learn | ret_A | SOM own/other')
    for l, lv in LEVELS.items():
        rs = [r for r in d.values() if r['level'] == l]
        if not rs:
            continue
        m = lambda k: np.nanmean([r[k] for r in rs])
        g = sum(r['rho_free'] > 0.8 and r['rho_inh'] < 0.45 for r in rs)
        print(f"{l:<10} {str(lv):<22} | {g}/{len(rs)} | {m('rho_free'):.3f} {m('rho_inh'):.3f} | {m('S'):+.2f} | "
              f"{m('S_learn'):+.2f}±{np.nanstd([r['S_learn'] for r in rs]):.2f} | {m('ret_A'):.3f} | "
              f"{np.mean([r['som_A'][0] for r in rs]):.1f}/{np.mean([r['som_A'][1] for r in rs]):.1f}")


def plot():
    import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
    d = json.load(open(OUT)); L = list(LEVELS); x = np.arange(len(L))
    R = {l: [r for r in d.values() if r['level'] == l] for l in L}
    fig, ax = plt.subplots(1, 2, figsize=(11, 4.2))
    for k, c, lab in (('S', 'C0', 'frozen selectivity S (Yang Fig. 5)'), ('S_learn', 'C3', 'learned recall S_learn')):
        mu = [np.nanmean([r[k] for r in R[l]]) for l in L]; sd = [np.nanstd([r[k] for r in R[l]]) for l in L]
        ax[0].errorbar(x, mu, sd, marker='o', capsize=3, color=c, label=lab)
    for i, l in enumerate(L):
        g = sum(r['rho_free'] > 0.8 and r['rho_inh'] < 0.45 for r in R[l])
        ax[0].text(i, 1.08, f'{g}/{len(R[l])}', ha='center', fontsize=9)
    ax[0].text(-0.45, 1.08, 'gated:', ha='right', fontsize=9)
    ax[0].set_ylim(-0.4, 1.15); ax[0].axhline(0, color='0.8', lw=0.8); ax[0].axhline(0.5, color='0.8', ls=':', lw=0.8)
    lab = [f'{l}\nq {LEVELS[l][0]}\n{LEVELS[l][1]} / {LEVELS[l][2]}' for l in L]
    for a in ax:
        a.set_xticks(x); a.set_xticklabels(lab, fontsize=7.5); a.spines[['top', 'right']].set_visible(False)
    ax[0].set_ylabel('selectivity'); ax[0].legend(fontsize=8, loc='lower left')
    ax[0].set_title('(a) gating and selectivity, 10 seeds', fontsize=10)
    own = [np.mean([r['som_A'][0] for r in R[l]]) for l in L]; oth = [np.mean([r['som_A'][1] for r in R[l]]) for l in L]
    ax[1].plot(x, own, 'o-', color='C2', label='SOM of the MD-on channel')
    ax[1].plot(x, oth, 's-', color='C1', label='SOM of the MD-off channel')
    ax[1].set_ylabel('SOM rate during context A (Hz)'); ax[1].legend(fontsize=8)
    ax[1].set_title('(b) SOM rates (high levels: MD no longer drives VIP, both SOM stay on)', fontsize=9)
    fig.supxlabel('cross-talk level: MD→VIP spill-over q; VIP→SOM cross / SOM→dendrite cross (fraction of each channel’s connections that go to the other channel)', fontsize=9)
    fig.tight_layout(); f = os.path.join(PROOT, 'figures', 'crosstalk_combined.png'); fig.savefig(f, dpi=150); print('saved', f)


if __name__ == '__main__':
    if sys.argv[1] == 'plot':
        plot()
    elif sys.argv[1] == 'run':
        run(int(sys.argv[2]) if len(sys.argv) > 2 else 38)
    elif sys.argv[1] == 'analyse':
        analyse()
