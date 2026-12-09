"""split_cause.py -- why do single cells split by seed at 50% overlap? (PLAN_robustness step 10, 2026-12-08)

With the continuous plasticity update and 12-s blocks (L = 4) at f = 0.5, 8 of 10 seeds keep the
previous context (S 0.85-1.0) and 2 do not (seeds 43, 45: 0.31, 0.33; alternation_experiment_canonical.json).
In the failing seeds the shared afferents on the current context's branch keep cycling
(~0.33 at the end of each inhibited block, ~0.9 after each open block); in the others they
fall below ~0.3 once and then stay at ~0.11.

This re-runs the same protocol (same seeds, same call as alternation_experiment._job) and records,
per epoch and per synapse on each branch, the calcium drive (alpha_d, alpha_p: time above
theta_d / theta_p) and the pending plasticity state (m_lo, m_hi, W) of ContinuousYangUpdate.

Prediction (written before running): the split is decided during inhibited blocks. In failing
seeds the shared synapses' alpha_d under inhibition is smaller (or vanishes as w approaches 1),
so they do not get below the point from which the next open block can no longer re-potentiate
them. No confident prediction for which circuit property sets alpha_d per seed.

Result 1 (2026-12-08): reproduces the stored runs exactly. Prediction WRONG: every inhibited block
brings the shared synapses to the same point (rho ~0.33, w ~1). The split happens when the branch
re-opens: open-block alpha_d is saturated (~3 s per 3 s), so the shared synapses re-potentiate only if
alpha_p > ~0.67 s (gamma_d*3/gamma_p). At w = 1 alpha_p was 2.8 s in the first block but 0.03-2.9 s at
re-opening, lower where the open branch is more disinhibited (vs SOM on it: Spearman +0.75, vs VIP
-0.74, p < 0.001); alpha_p at re-opening predicts the shared synapses' end state (+0.83, p < 0.001).
Test ('test', 60 runs): one 3-s epoch of context A from set weights: A-only rho 1/3 or 0.92, shared
1/3, MD rate x0.75 / x1 / x1.25, seeds 42-51, branch voltage recorded. Prediction (before running):
with strong A-only synapses the open branch sits higher (closer to E_NMDA = 0 mV), so the shared
synapses' calcium (driving force E - V) and alpha_p fall; more so with more MD drive.
Result 2 (2026-12-08, 60 runs): prediction HOLDS. Shared synapses at w = 1, MD x0.75 / x1 / x1.25:
  A-only weak (w = 1):   alpha_p 1.46 / 2.83 / 2.88, branch median V -41.5 / -10.8 / -10.7 mV
  A-only strong (w 2.8): alpha_p 2.04 / 0.27 / 0.01, branch median V  -9.7 /  -5.6 /  -5.5 mV
NMDA calcium of a weak synapse is non-monotonic in branch voltage. Strong own synapses plus full
disinhibition put the plateau near E_NMDA (0 mV), so a weak shared synapse loses driving force,
is depressed in each re-opened block, and weight feedback locks it low. With weaker disinhibition
the plateau sits lower and the shared synapses re-potentiate (recency).
Caveat: Yang Eq. 13 drives calcium with the NMDA current (reversal 0 mV); a calcium flux with its
own reversal (~+120 mV, GHK) would not lose driving force at -5 mV. Checked (ca_driving_check.py):
with E_Ca = +120 mV the collapse is gone and the previous context is lost at f = 0.5 in 0/10 seeds.
Run:     <py> -I experiments/split_cause.py run [n_workers]
         <py> -I experiments/split_cause.py test [n_workers]
Analyse: <py> -I experiments/split_cause.py analyse
Out:     results/current/split_cause.json
"""
import os, sys, json, time
import numpy as np
from concurrent.futures import ProcessPoolExecutor, as_completed
PROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path[:0] = [os.path.join(PROOT, 'model'), PROOT, os.path.join(PROOT, 'experiments')]
OUT = os.path.join(PROOT, 'results', 'current', 'split_cause.json')
SEEDS = list(range(42, 52))
F, L = 0.5, 4
GAMMA_RATIO_THR = 39.949 * 3.0 / 177.552   # alpha_p at which gamma_p*alpha_p = gamma_d*alpha_d with alpha_d = 3 s


def job(seed):
    from brian2 import prefs
    prefs.codegen.target = 'cython'
    import src.v2.plasticity as PL
    import context_circuit as CC
    from alternation_experiment import schedule
    log = []

    class Probe(PL.ContinuousYangUpdate):
        def step(self, ad, ap, active=None):
            out = super().step(ad, ap, active)
            log.append(dict(ad=np.asarray(ad).tolist(), ap=np.asarray(ap).tolist(), prov=out.tolist(),
                            m_lo=self.m_lo.tolist(), m_hi=self.m_hi.tolist(), W=self.W.tolist()))
            return out
    CC.ContinuousYangUpdate = Probe
    t0 = time.time()
    sch = schedule(L)
    r = CC.run_context_protocol(sch, T=3.0, input_mode='patterns', overlap=F, inhibition=True, seed_val=seed,
                                ca_drive='nmda')   # a study of Yang's calcium (pinned 2026-12-08)
    n = len(sch)
    assert len(log) == 2 * n, len(log)
    br = {b: {k: [log[2 * e + b][k] for e in range(n)] for k in log[0]} for b in (0, 1)}
    traj_keys = [k for k in r['traj'][0] if not k.endswith('_syn')]
    return dict(seed=seed, schedule=sch, idx_A=r['idx_A'], idx_B=r['idx_B'], branch=br,
                traj={k: [t[k] for t in r['traj']] for k in traj_keys},
                extra={k: v for k, v in r.items() if k not in ('traj', 'idx_A', 'idx_B') and
                       isinstance(v, (int, float, str, list)) and len(str(v)) < 2000},
                wall_s=round(time.time() - t0, 1))


TEST_OUT = OUT.replace('.json', '_test.json')


def job_test(seed, ao_rho, md_scale):
    from brian2 import prefs
    prefs.codegen.target = 'cython'
    import src.v2.plasticity as PL
    import context_circuit as CC
    log = []

    class Probe(PL.ContinuousYangUpdate):
        def step(self, ad, ap, active=None):
            log.append(dict(ad=np.asarray(ad).tolist(), ap=np.asarray(ap).tolist()))
            return super().step(ad, ap, active)
    CC.ContinuousYangUpdate = Probe
    n_pat = 20; n_sh = int(round(F * n_pat)); n_aff = 2 * n_pat - n_sh
    A = np.arange(0, n_pat); B = np.arange(n_pat - n_sh, 2 * n_pat - n_sh)
    sh = np.intersect1d(A, B); ao = np.setdiff1d(A, B)
    r0 = np.full(n_aff, 1 / 3); r0[ao] = ao_rho
    r = CC.run_context_protocol([0], T=3.0, input_mode='patterns', overlap=F, inhibition=True, seed_val=seed, ca_drive='nmda',
                                md_on_rate=25.0 * md_scale, rho_init_syn=(r0, np.full(n_aff, 1 / 3)), record_dend=True)
    assert list(r['idx_A']) == A.tolist() and list(r['idx_B']) == B.tolist()
    t = r['traj'][0]; g = log[0]
    ad, ap = np.array(g['ad']), np.array(g['ap'])
    return dict(seed=seed, ao_rho=ao_rho, md_scale=md_scale, ap_shared=float(ap[sh].mean()), ad_shared=float(ad[sh].mean()),
                ap_aonly=float(ap[ao].mean()), dV0=t['dV0'], dV0_pct=t['dV0_pct'], plat0=t['plat0'],
                som0_hz=t['som0_hz'], vip0_hz=t['vip0_hz'])


def test(nw):
    done = json.load(open(TEST_OUT)) if os.path.exists(TEST_OUT) else {}
    jobs = [(s, a, m) for s in SEEDS for a in (1 / 3, 0.92) for m in (0.75, 1.0, 1.25)]
    key = lambda s, a, m: f'{s}_{a:.2f}_{m}'
    jobs = [j for j in jobs if key(*j) not in done]
    print(f'{len(jobs)} jobs ({len(done)} done), {nw} workers', flush=True)
    with ProcessPoolExecutor(nw, max_tasks_per_child=1) as ex:
        fs = {ex.submit(job_test, *j): j for j in jobs}
        for fu in as_completed(fs):
            r = fu.result(); done[key(r['seed'], r['ao_rho'], r['md_scale'])] = r
            json.dump(done, open(TEST_OUT, 'w'))
    print('done', flush=True)


def analyse_test():
    d = list(json.load(open(TEST_OUT)).values())
    print('A-only rho  MD x | ap shared (s/3 s) | ap A-only | dend V mean (median) mV | plateau frac | SOM0 Hz | n')
    for a in (1 / 3, 0.92):
        for m in (0.75, 1.0, 1.25):
            rs = [r for r in d if abs(r['ao_rho'] - a) < 1e-6 and r['md_scale'] == m]
            f = lambda k: (np.mean([r[k] for r in rs]), np.std([r[k] for r in rs]))
            print(f"{a:.2f}        {m:<4} | {f('ap_shared')[0]:.2f} +- {f('ap_shared')[1]:.2f} | {f('ap_aonly')[0]:.2f} | "
                  f"{f('dV0')[0]:.1f} ({np.mean([r['dV0_pct'][2] for r in rs]):.1f}) | {f('plat0')[0]:.2f} | {f('som0_hz')[0]:.2f} | {len(rs)}")


def run(nw):
    done = json.load(open(OUT)) if os.path.exists(OUT) else {}
    todo = [s for s in SEEDS if str(s) not in done]
    print(f'{len(todo)} jobs ({len(done)} done), {nw} workers', flush=True)
    with ProcessPoolExecutor(nw, max_tasks_per_child=1) as ex:
        fs = {ex.submit(job, s): s for s in todo}
        for fu in as_completed(fs):
            r = fu.result(); done[str(r['seed'])] = r
            json.dump(done, open(OUT, 'w'))
            print(f"seed {r['seed']} done ({r['wall_s']} s)", flush=True)
    print('done', flush=True)


def analyse():
    d = json.load(open(OUT))
    print('traj keys:', list(next(iter(d.values()))['traj']))
    for s, r in sorted(d.items()):
        A, B = set(r['idx_A']), set(r['idx_B']); sh = sorted(A & B)
        sch = np.array(r['schedule'])
        for b in (0, 1):
            g = r['branch'][str(b)] if str(b) in r['branch'] else r['branch'][b]
            P = np.array(g['prov'])[:, sh]; AD = np.array(g['ad'])[:, sh]; AP = np.array(g['ap'])[:, sh]
            inh = sch != b            # epochs in which this branch is inhibited
            print(f"seed {s} b{b}: shared end {P[-1].mean():.2f} | inhibited: ad {AD[inh].mean():.3f} ap {AP[inh].mean():.3f}"
                  f" | open: ad {AD[~inh].mean():.3f} ap {AP[~inh].mean():.3f}")


def plot():
    """figures/split_cause.png: (a) shared synapses on the current branch, keep vs lose seeds;
    (b) potentiation time of shared synapses at re-opening vs VIP drive of that channel;
    (c) the test: shared synapses' potentiation time vs branch voltage."""
    import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
    from scipy.stats import spearmanr
    d = json.load(open(OUT)); dt = list(json.load(open(TEST_OUT)).values())
    a = json.load(open(os.path.join(PROOT, 'results', 'current', 'alternation_experiment_canonical.json')))
    fig, ax = plt.subplots(1, 3, figsize=(15, 4.4))
    keep_c, lose_c = '#0072B2', '#D55E00'
    nkeep = nlose = 0
    for s, r in sorted(d.items()):
        sh = sorted(set(r['idx_A']) & set(r['idx_B']))
        P = np.array(r['branch']['1']['prov'])[:, sh].mean(1)
        sprev = a[f'md_f{F}_L{L}_s{s}']['readout_end']['S_A']
        ax[0].plot(np.arange(1, len(P) + 1), P, color=keep_c if sprev > 0.5 else lose_c, lw=1.2, alpha=0.85)
        nkeep += sprev > 0.5; nlose += sprev <= 0.5
    sch = np.array(next(iter(d.values()))['schedule'])
    for e in np.where(sch == 0)[0]:
        ax[0].axvspan(e + 0.5, e + 1.5, color='0.92', lw=0)
    ax[0].plot([], [], color=keep_c, label=f'previous context kept ({nkeep} seeds)')
    ax[0].plot([], [], color=lose_c, label=f'previous context lost ({nlose} seeds)')
    ax[0].set(xlabel='epoch (grey = context A, branch 1 inhibited)', ylabel='mean ρ of shared synapses on branch 1',
              title='(a) shared inputs, current branch (f = 0.5, 12-s blocks)', ylim=(0, 1))
    ax[0].legend(frameon=False, fontsize=8, loc='upper right')
    X, Y, Z = [], [], []
    for s, r in sorted(d.items()):
        sh = sorted(set(r['idx_A']) & set(r['idx_B'])); sch = np.array(r['schedule'])
        for b in (0, 1):
            AP = np.array(r['branch'][str(b)]['ap'])[:, sh]; Pend = np.array(r['branch'][str(b)]['prov'])[-1, sh].mean()
            starts = [e for e in range(len(sch)) if sch[e] == b and (e == 0 or sch[e - 1] != b)]
            X.append(np.mean(np.array(r['traj'][f'vip{b}_hz'])[sch == b])); Y.append(AP[starts[1]].mean()); Z.append(Pend)
    X, Y, Z = map(np.array, (X, Y, Z))
    sc = ax[1].scatter(X, Y, c=Z, cmap='viridis', vmin=0.1, vmax=0.9, s=40, edgecolor='k', lw=0.4)
    ax[1].axhline(GAMMA_RATIO_THR, color='0.4', ls='--', lw=1)
    ax[1].text(X.min(), GAMMA_RATIO_THR + 0.08, 'potentiation wins above (γd·3 s/γp)', fontsize=8, color='0.3')
    rho, pv = spearmanr(X, Y)
    ax[1].set(xlabel='VIP rate of the open channel (Hz)', ylabel='α_p of shared synapses at re-opening (s per 3 s)',
              title=f'(b) re-opening: more VIP, less potentiation (ρs {rho:+.2f})')
    fig.colorbar(sc, ax=ax[1], label='shared ρ at the end')
    for ao, mk, lab in ((1 / 3, 'o', 'A-only weak (w = 1)'), (0.92, 's', 'A-only strong (w = 2.8)')):
        for m, col in ((0.75, '#CC79A7'), (1.0, '#009E73'), (1.25, '#E69F00')):
            rs = [r for r in dt if abs(r['ao_rho'] - ao) < 1e-6 and r['md_scale'] == m]
            ax[2].scatter([r['dV0_pct'][2] for r in rs], [r['ap_shared'] for r in rs], marker=mk, color=col,
                          s=30, alpha=0.8, edgecolor='k', lw=0.3)
    for m, col in ((0.75, '#CC79A7'), (1.0, '#009E73'), (1.25, '#E69F00')):
        ax[2].scatter([], [], color=col, label=f'MD rate ×{m}')
    ax[2].scatter([], [], marker='o', color='w', edgecolor='k', label='A-only weak (w = 1)')
    ax[2].scatter([], [], marker='s', color='w', edgecolor='k', label='A-only strong (w = 2.8)')
    ax[2].axhline(GAMMA_RATIO_THR, color='0.4', ls='--', lw=1)
    ax[2].set(xlabel='median branch-0 voltage over the epoch (mV)', ylabel='α_p of shared synapses at w = 1 (s per 3 s)',
              title='(c) test: one epoch of A, set weights, 10 seeds')
    ax[2].legend(frameon=False, fontsize=8)
    for x in ax:
        x.spines[['top', 'right']].set_visible(False)
    fig.tight_layout()
    fp = os.path.join(PROOT, 'figures', 'split_cause.png')
    fig.savefig(fp, dpi=150, facecolor='white'); print('saved', fp)


if __name__ == '__main__':
    if sys.argv[1] == 'run':
        run(int(sys.argv[2]) if len(sys.argv) > 2 else 10)
    elif sys.argv[1] == 'analyse':
        analyse()
    elif sys.argv[1] == 'test':
        test(int(sys.argv[2]) if len(sys.argv) > 2 else 38)
    elif sys.argv[1] == 'analyse_test':
        analyse_test()
    elif sys.argv[1] == 'plot':
        plot()
