"""md2som_control.py -- step 16 (2026-12-09): does MD control onto SOM rescue gating at realistic local wiring?

Step 15: with VIP -> SOM wired at random (the density measured in slices, ~50% cross-talk between two
channels) the model does not gate (0/10). In Yang 2016 Fig. 5e,f the control also reaches SOM directly;
VIP inhibition is then near-uniform and selectivity comes from which SOM cells the control keeps active.
Here MD_k excites the SOM cells of the OTHER channel (the branch to keep closed; context_circuit
md2som_frac, md2som_nS), with LOCAL wiring made realistic: VIP -> SOM random (p_vip2som_cross 0.6 = own).
MD_k drives its own half of the VIP cells (default); with random VIP -> SOM that half has no channel meaning,
which is Yang's scheme (control onto 50% of VIP). md_vip_frac 1.0 was the first choice and was dropped: it
holds total MD drive constant, so each VIP cell gets half the input and VIP falls from 34 to 0.3 Hz (smoke
test before any run; this also confounds step 15's levels with q >= 0.75). The channel specificity then sits in the
long-range MD -> SOM projection, where the literature finds channels more plausible
(docs/reports/LIT_md_vip_wiring.md). Gating 2026-11-02 (gating_selectivity_fig5.py panels e, f, old synapse,
frozen S only, 2.25 nS set by hand) suggested this works; not tested on the canonical model with learning.

Stages:
  'calib'    md2som_nS in G_GRID x md2som_frac in {0.5, 1.0} x SOM -> dendrite cross in {0, 0.2}, plus MD -> SOM
             off; specificity_test.measure (gating 8 x 3 s, frozen S, learning A then B with the 10-Hz recall
             S_learn), seeds 42-46.
             Selection rule (fixed before running): at SOM -> dendrite cross 0, the setting with the smallest
             total MD -> SOM drive (frac x nS) that gates 5/5 seeds (rho_free > 0.8, rho_inh < 0.45) with mean S
             and S_learn >= 0.85; ties -> frac 0.5.
  'validate' at the chosen setting: measure over 20 seeds (42-61); MD -> SOM cross-talk md2som_cross in
             {0.1, 0.2, 0.3, 0.5} x 10 seeds; SOM -> dendrite cross 0.2 over 10 seeds; alternation (12-s blocks,
             50 Hz) at f = 0 / 0.25 / 0.5 x 10 seeds with the recall readout.
Smoke test (one seed, 2 s, MD on, before any gating run): random VIP -> SOM silences both SOM channels (2.8 Hz);
the closed channel's SOM is back at ~30 Hz with 1 nS at 50% targeting or ~0.75 nS at 100% (145 Hz at 2 nS).
Prediction (before running): the settings that bring the closed SOM to ~30 Hz restore gating with random
VIP -> SOM (5/5, S and S_learn >= 0.85), also at SOM -> dendrite cross 0.2; MD -> SOM tolerates >= 20% cross-talk (more
than VIP -> SOM's ~6%, because the closed channel's SOM is driven, not merely spared); alternation as in the
canonical model at f <= 0.25.

Result (2026-12-09, PLAN_robustness step 16): MD -> SOM off 0/5 gated. Chosen 50% at 1 nS: 5/5 (S 0.94,
S_learn 0.92); 20 seeds 18/20, S 0.90, S_learn 0.89. SOM -> dendrite 0.2: 7/10. MD -> SOM cross-talk 10 / 20 /
30 / 50%: 8 / 6 / 5 / 3 of 10. Alternation S cur / prev: f 0 0.84 / 0.85, 0.25 0.76 / 0.82, 0.5 0.38 / 0.08.
Gating rescued from random VIP -> SOM; specificity moves to MD -> SOM, which tolerates < 10%.

Run:     <py> -I experiments/md2som_control.py calib|validate [n_workers]
Analyse: <py> -I experiments/md2som_control.py analyse | plot
Out:     results/current/md2som_control.json, figures/md2som_control.png
"""
import os, sys, json
import numpy as np
from concurrent.futures import ProcessPoolExecutor, as_completed
PROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path[:0] = [os.path.join(PROOT, 'model'), PROOT, os.path.join(PROOT, 'experiments')]
OUT = os.path.join(PROOT, 'results', 'current', 'md2som_control.json')
REAL = dict(p_vip2som_cross=0.6, vip2som_scale=0.25)   # realistic local wiring: VIP->SOM random; MD drives half the VIP
G_GRID = [0.25, 0.5, 0.75, 1.0, 1.5, 2.0]
FRACS = [0.5, 1.0]
SD_X = [0.0, 0.2]
CAL_SEEDS = list(range(42, 47))
XT = [0.1, 0.2, 0.3, 0.5]


def load():
    return json.load(open(OUT)) if os.path.exists(OUT) else {}


def kw_for(frac, g, sdx=0.0, xm=0.0):
    kw = dict(REAL)
    if frac > 0:
        kw.update(md2som_frac=float(frac), md2som_nS=float(g))
        if xm:
            kw['md2som_cross'] = float(xm)
    if sdx:
        kw['som2dend_cross'] = float(sdx)
    return kw


def job_measure(frac, g, sdx, xm, seed):
    from specificity_test import measure
    r = measure(kw_for(frac, g, sdx, xm), seed)
    return dict(r, kind='measure', frac=frac, g=g, sdx=sdx, xm=xm)


def job_alt(frac, g, f, seed):
    from brian2 import prefs
    prefs.codegen.target = 'cython'
    import context_circuit as CC
    from alternation_experiment import schedule
    from readout import readout_S
    kw = kw_for(frac, g)

    def run(*a, **c):
        return CC.run_context_protocol(*a, **{**kw, **c})
    sch = schedule(4)
    r = run(sch, T=3.0, input_mode='patterns', overlap=f, inhibition=True, seed_val=seed)
    rho0 = r['traj'][-1]['rho0_syn']; rho1 = r['traj'][-1]['rho1_syn']; last = sch[-1]
    ro = readout_S(rho0, rho1, f, seed, run=run)
    return dict(kind='alt', frac=frac, g=g, f=f, seed=seed, S_cur=ro['S_A' if last == 0 else 'S_B'],
                S_prev=ro['S_B' if last == 0 else 'S_A'],
                som=[float(np.mean([t['som0_hz'] for t in r['traj']])), float(np.mean([t['som1_hz'] for t in r['traj']]))])


def key(j):
    return '_'.join(str(x) for x in (j[0].__name__,) + tuple(j[1:]))


def pool(J, nw):
    done = load()
    J = [j for j in J if key(j) not in done]
    print(f'{len(J)} jobs, {nw} workers', flush=True)
    with ProcessPoolExecutor(nw, max_tasks_per_child=1) as ex:
        fs = {ex.submit(j[0], *j[1:]): j for j in J}
        for fu in as_completed(fs):
            j = fs[fu]
            try:
                r = fu.result()
            except Exception as e:
                print(key(j), 'ERROR', repr(e), flush=True); continue
            done = load(); done[key(j)] = r; json.dump(done, open(OUT, 'w'))
    print('stage done', flush=True)


def gated(r):
    return r['rho_free'] > 0.8 and r['rho_inh'] < 0.45


def rows_of(d, sel):
    return [r for r in d.values() if isinstance(r, dict) and r.get('kind') == 'measure' and sel(r)]


def choose(d):
    cands = []
    for frac in FRACS:
        for g in G_GRID:
            rs = rows_of(d, lambda r: r['frac'] == frac and r['g'] == g and r['sdx'] == 0 and r['xm'] == 0
                         and r['seed'] in CAL_SEEDS)
            if len(rs) < len(CAL_SEEDS):
                continue
            ok = all(gated(r) for r in rs) and np.nanmean([r['S'] for r in rs]) >= 0.85 and \
                np.nanmean([r['S_learn'] for r in rs]) >= 0.85
            if ok:
                cands.append((frac * g, frac, g))
    if not cands:
        return None
    cands.sort(key=lambda c: (c[0], c[1]))
    return [cands[0][1], cands[0][2]]


def summ(rs):
    m = lambda k: np.nanmean([r[k] for r in rs])
    return (f"gated {sum(gated(r) for r in rs)}/{len(rs)} free {m('rho_free'):.3f} inh {m('rho_inh'):.3f} "
            f"S {m('S'):+.2f} S_learn {m('S_learn'):+.2f}±{np.nanstd([r['S_learn'] for r in rs]):.2f} "
            f"SOM open/closed {np.mean([r['som_A'][0] for r in rs]):.1f}/{np.mean([r['som_A'][1] for r in rs]):.1f}")


def analyse():
    d = load()
    print('realistic local wiring:', REAL)
    for sdx in SD_X:
        rs = rows_of(d, lambda r: r['frac'] == 0 and r['sdx'] == sdx and r['seed'] in CAL_SEEDS)
        if rs:
            print(f'MD->SOM off, SOM->dend cross {sdx}: {summ(rs)}')
        for frac in FRACS:
            for g in G_GRID:
                rs = rows_of(d, lambda r: r['frac'] == frac and r['g'] == g and r['sdx'] == sdx and r['xm'] == 0
                             and r['seed'] in CAL_SEEDS)
                if rs:
                    print(f'  frac {frac} g {g:>3} nS, SOM->dend {sdx}: {summ(rs)}')
    ch = d.get('chosen') or choose(d)
    print('chosen (frac, nS):', ch, '(stored:', d.get('chosen'), ')')
    if not ch:
        return
    frac, g = ch
    rs = rows_of(d, lambda r: r['frac'] == frac and r['g'] == g and r['sdx'] == 0 and r['xm'] == 0)
    print(f'VALIDATE {len(rs)} seeds: {summ(rs)}')
    rs = rows_of(d, lambda r: r['frac'] == frac and r['g'] == g and r['sdx'] == 0.2 and r['xm'] == 0)
    if rs:
        print(f'SOM->dend cross 0.2, {len(rs)} seeds: {summ(rs)}')
    for xm in XT:
        rs = rows_of(d, lambda r: r['frac'] == frac and r['g'] == g and r['sdx'] == 0 and r['xm'] == xm)
        if rs:
            print(f'MD->SOM cross {xm}: {summ(rs)}')
    al = [r for r in d.values() if isinstance(r, dict) and r.get('kind') == 'alt']
    for f in (0.0, 0.25, 0.5):
        rs = [r for r in al if r['f'] == f]
        if rs:
            print(f"alternation f {f}: S cur {np.mean([r['S_cur'] for r in rs]):+.2f} prev {np.mean([r['S_prev'] for r in rs]):+.2f}"
                  f" +- {np.std([r['S_prev'] for r in rs]):.2f} kept {sum(r['S_prev'] > 0.5 for r in rs)}/{len(rs)}")


def plot():
    import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
    d = load(); ch = d.get('chosen')
    fig, ax = plt.subplots(1, 4, figsize=(17, 4))
    for i, sdx in enumerate(SD_X):
        a = ax[i]
        off = rows_of(d, lambda r: r['frac'] == 0 and r['sdx'] == sdx and r['seed'] in CAL_SEEDS)
        for frac, c in zip(FRACS, ('C1', 'C0')):
            for k, ls in (('S', '--'), ('S_learn', '-')):
                y = [np.nanmean([r[k] for r in rows_of(d, lambda r: r['frac'] == frac and r['g'] == g and r['sdx'] == sdx
                                                          and r['xm'] == 0 and r['seed'] in CAL_SEEDS)]) for g in G_GRID]
                a.plot(G_GRID, y, ls, marker='o', color=c, label=f'{int(frac * 100)}% of closed SOM targeted: {k}')
        if off:
            a.axhline(np.nanmean([r['S_learn'] for r in off]), color='0.5', ls=':', label='MD→SOM off: S_learn')
        a.axhline(0.85, color='0.8', lw=0.8)
        a.set_xlabel('MD→SOM weight (nS)'); a.set_ylabel('selectivity (5 seeds)'); a.set_ylim(-0.4, 1.05)
        a.set_title(f'({"ab"[i]}) VIP→SOM random, SOM→dendrite cross {sdx}', fontsize=9.5)
        if i == 0:
            a.legend(fontsize=7)
    if ch:
        frac, g = ch
        xs = [0.0] + XT
        R = [rows_of(d, lambda r, x=x: r['frac'] == frac and r['g'] == g and r['sdx'] == 0 and r['xm'] == x) for x in xs]
        ok = [i for i, r in enumerate(R) if r]
        for k, c in (('S', 'C0'), ('S_learn', 'C3')):
            ax[2].errorbar([xs[i] for i in ok], [np.nanmean([r[k] for r in R[i]]) for i in ok],
                           [np.nanstd([r[k] for r in R[i]]) for i in ok], marker='o', capsize=3, color=c, label=k)
        for i in ok:
            ax[2].text(xs[i], 1.03, f'{sum(gated(r) for r in R[i])}/{len(R[i])}', ha='center', fontsize=8)
        ax[2].set_xlabel('MD→SOM cross-talk (fraction of targets in own channel)'); ax[2].set_ylim(-0.4, 1.1)
        ax[2].legend(fontsize=8); ax[2].axhline(0.5, color='0.8', ls=':')
        ax[2].set_title(f'(c) leak in MD→SOM itself ({int(frac * 100)}%, {g} nS)', fontsize=9.5)
        cs = json.load(open(os.path.join(PROOT, 'results', 'current', 'alternation_experiment_canonical_continuous_readout_summary.json')))
        al = [r for r in d.values() if isinstance(r, dict) and r.get('kind') == 'alt']
        F = [0.0, 0.25, 0.5]
        for k, ck, ls, mk in (('S_cur', 'S_current', '-', 'o'), ('S_prev', 'S_previous', '--', 's')):
            nm = 'current' if k == 'S_cur' else 'previous'
            ax[3].errorbar(F, [cs[f'md_f{f}_L4'][ck][0] for f in F], [cs[f'md_f{f}_L4'][ck][1] for f in F], ls=ls,
                           marker=mk, color='k', capsize=3, label=f'canonical: {nm}')
            if al:
                ax[3].errorbar(F, [np.mean([r[k] for r in al if r['f'] == f]) for f in F],
                               [np.std([r[k] for r in al if r['f'] == f]) for f in F], ls=ls, marker=mk, color='C3',
                               capsize=3, label=f'random local wiring + MD→SOM: {nm}')
        ax[3].axhline(0.5, color='0.8', ls=':'); ax[3].set_xticks(F); ax[3].legend(fontsize=7)
        ax[3].set_xlabel('input overlap f'); ax[3].set_ylabel('recall S (10 seeds)')
        ax[3].set_title('(d) A/B alternation, 12-s blocks, 50 Hz', fontsize=9.5)
    for a in ax:
        a.spines[['top', 'right']].set_visible(False)
    fig.tight_layout(); f = os.path.join(PROOT, 'figures', 'md2som_control.png'); fig.savefig(f, dpi=150); print('saved', f)


if __name__ == '__main__':
    st, nw = sys.argv[1], (int(sys.argv[2]) if len(sys.argv) > 2 else 38)
    if st == 'calib':
        J = [(job_measure, 0, 0, sdx, 0, s) for sdx in SD_X for s in CAL_SEEDS]
        J += [(job_measure, fr, g, sdx, 0, s) for fr in FRACS for g in G_GRID for sdx in SD_X for s in CAL_SEEDS]
        pool(J, nw)
        d = load(); d['chosen'] = choose(d); json.dump(d, open(OUT, 'w')); print('chosen =', d['chosen'])
    elif st == 'validate':
        d = load(); ch = d.get('chosen')
        if not ch:
            print('no MD->SOM setting passed the rule; nothing to validate'); sys.exit(0)
        fr, g = ch
        J = [(job_measure, fr, g, 0.0, 0, s) for s in range(47, 62)]
        J += [(job_measure, fr, g, 0.2, 0, s) for s in range(47, 52)]
        J += [(job_measure, fr, g, 0.0, xm, s) for xm in XT for s in range(42, 52)]
        J += [(job_alt, fr, g, f, s) for f in (0.0, 0.25, 0.5) for s in range(42, 52)]
        pool(J, nw)
    elif st == 'analyse':
        analyse()
    elif st == 'plot':
        plot()
