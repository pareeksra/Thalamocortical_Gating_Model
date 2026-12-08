"""ca_driving_check.py -- does step 10's mechanism survive a calcium-specific driving force? (2026-12-08)

Step 10 (split_cause.py): at 50% overlap single cells keep the previous context when the open branch
is so depolarised (plateau near E_NMDA = 0 mV) that weak shared synapses lose the driving force for
calcium. That rests on Yang's Eq. 13: calcium is the leaky integral of the NMDA current, whose
driving force is (0 mV - V). Calcium influx through NMDA receptors has its own reversal, near
+120 mV, so it would not vanish at -5 mV.

Here the calcium term's driving force is replaced by (E_Ca - V), E_Ca = +120 mV, scaled so it equals
the default at a reference voltage (Yang's thresholds were set for the default). Two references
bracket the calibration: -10 mV (open-branch plateau in the first learning epoch; the inhibited
branch then gets ~3x less calcium than before) and -40 mV (the open plateau gets ~3x more).
  identity  (rev 0, ref -10): must reproduce the default exactly (seed 42 only).
  'test'    one 3-s epoch of A from set weights (as split_cause test): shared synapses at w = 1,
            A-only rho 1/3 or 0.92, MD x0.75 / x1 / x1.25, seeds 42-51.
  'alt'     the alternation protocol (32 x 3 s, L = 4, 50 Hz) at f = 0 (does gating and learning
            still work?) and f = 0.5 (does the previous context survive?), seeds 42-51, readout as
            alternation_experiment (plasticity frozen, 10 Hz).

Prediction (written before running): with E_Ca = +120 mV a weak synapse keeps its calcium on a
depolarised branch, so at MD x1 its alpha_p with strong own synapses stays high (no collapse to
~0.3 s); the shared synapses re-potentiate when their branch re-opens and at f = 0.5 the previous
context is lost in most seeds (recency, as with the per-epoch update). If so, step 10's result is a
property of Yang's calcium model, not of the circuit. Gating at f = 0 should survive at ref -10 mV;
at ref -40 mV the inhibited branch may start to potentiate.

Result (2026-12-08, 182 runs): prediction HOLDS. Identity setting reproduces the default exactly.
  Test, strong own synapses, shared at w = 1, alpha_p at MD x0.75 / x1 / x1.25: Yang (NMDA current)
  2.04 / 0.27 / 0.01 s; E_Ca, ref -10 mV: 2.33 / 2.87 / 2.89; ref -40 mV: 2.83 / 2.94 / 2.95.
  Alternation (12-s blocks, 10 seeds), S current / previous (previous kept, S > 0.5):
    f = 0:    0.94 / 0.95 (10/10) with every calcium model.
    f = 0.25: Yang 0.90 / 0.95 (10/10); ref -10 0.46 / 0.48 (6/10); ref -40 0.88 / 0.45 (5/10).
    f = 0.5:  Yang 0.92 / 0.83 (8/10);  ref -10 0.23 / 0.13 (0/10); ref -40 0.79 / 0.02 (0/10).
  Step 10's retention at f = 0.5 is a property of Yang's NMDA-current calcium. With a calcium-specific
  driving force the shared synapses re-potentiate on the open branch: recency (ref -40) or shared
  inputs strong on both branches (ref -10). Only disjoint inputs are fully protected.
Run:     <py> -I experiments/ca_driving_check.py run [n_workers]
Analyse: <py> -I experiments/ca_driving_check.py analyse
Out:     results/current/ca_driving_check.json
"""
import os, sys, json, time
import numpy as np
from concurrent.futures import ProcessPoolExecutor, as_completed
PROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path[:0] = [os.path.join(PROOT, 'model'), PROOT, os.path.join(PROOT, 'experiments')]
OUT = os.path.join(PROOT, 'results', 'current', 'ca_driving_check.json')
SEEDS = list(range(42, 52))
CA = {'nmda': None, 'ca_ref-10': (120.0, -10.0), 'ca_ref-40': (120.0, -40.0)}
IDENTITY = (0.0, -10.0)


def job_test(cname, seed, ao_rho, md_scale):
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
    cd = IDENTITY if cname == 'identity' else CA[cname]
    n_pat = 20; n_sh = 10; n_aff = 2 * n_pat - n_sh
    A = np.arange(0, n_pat); B = np.arange(n_pat - n_sh, 2 * n_pat - n_sh)
    sh = np.intersect1d(A, B); ao = np.setdiff1d(A, B)
    r0 = np.full(n_aff, 1 / 3); r0[ao] = ao_rho
    r = CC.run_context_protocol([0], T=3.0, input_mode='patterns', overlap=0.5, inhibition=True, seed_val=seed,
                                md_on_rate=25.0 * md_scale, rho_init_syn=(r0, np.full(n_aff, 1 / 3)),
                                record_dend=True, ca_drive=cd)
    t = r['traj'][0]; ad, ap = np.array(log[0]['ad']), np.array(log[0]['ap'])
    ad1, ap1 = np.array(log[1]['ad']), np.array(log[1]['ap'])
    return dict(kind='test', ca=cname, seed=seed, ao_rho=ao_rho, md_scale=md_scale,
                ap_shared=float(ap[sh].mean()), ad_shared=float(ad[sh].mean()), ap_aonly=float(ap[ao].mean()),
                ad_shared_inh=float(ad1[sh].mean()), ap_shared_inh=float(ap1[sh].mean()),
                dV0_med=t['dV0_pct'][2], dV1_med=t['dV1_pct'][2])


def job_alt(cname, seed, f):
    from brian2 import prefs
    prefs.codegen.target = 'cython'
    from context_circuit import run_context_protocol
    from alternation_experiment import schedule
    from readout import readout_S
    t0 = time.time()
    sch = schedule(4)
    r = run_context_protocol(sch, T=3.0, input_mode='patterns', overlap=f, inhibition=True, seed_val=seed,
                             ca_drive=CA[cname])
    rho0 = np.array(r['traj'][-1]['rho0_syn']); rho1 = np.array(r['traj'][-1]['rho1_syn'])
    A, B = set(r['idx_A']), set(r['idx_B']); last = sch[-1]
    ro = readout_S(rho0.tolist(), rho1.tolist(), f, seed)
    cls = lambda ix, R: float(R[sorted(ix)].mean()) if len(ix) else float('nan')
    return dict(kind='alt', ca=cname, seed=seed, f=f,
                S_cur=ro['S_A' if last == 0 else 'S_B'], S_prev=ro['S_B' if last == 0 else 'S_A'],
                Aonly_b0=cls(A - B, rho0), Aonly_b1=cls(A - B, rho1), Bonly_b1=cls(B - A, rho1), Bonly_b0=cls(B - A, rho0),
                shared_b0=cls(A & B, rho0), shared_b1=cls(A & B, rho1),
                rho_traj_b1_shared=[float(np.array(t['rho1_syn'])[sorted(A & B)].mean()) if A & B else float('nan')
                                    for t in r['traj']],
                wall_s=round(time.time() - t0, 1))


def key(j):
    return '_'.join(str(x) for x in (j[0].__name__,) + tuple(j[1:]))


def run(nw):
    done = json.load(open(OUT)) if os.path.exists(OUT) else {}
    jobs = [(job_test, 'identity', 42, a, 1.0) for a in (1 / 3, 0.92)]
    jobs += [(job_test, c, s, a, m) for c in CA if c != 'nmda' for s in SEEDS for a in (1 / 3, 0.92)
             for m in (0.75, 1.0, 1.25)]
    jobs += [(job_alt, c, s, f) for c in ('ca_ref-10', 'ca_ref-40') for f in (0.0, 0.25, 0.5) for s in SEEDS]
    jobs = [j for j in jobs if key(j) not in done]
    print(f'{len(jobs)} jobs ({len(done)} done), {nw} workers', flush=True)
    with ProcessPoolExecutor(nw, max_tasks_per_child=1) as ex:
        fs = {ex.submit(j[0], *j[1:]): j for j in jobs}
        for fu in as_completed(fs):
            j = fs[fu]; r = fu.result(); done[key(j)] = r
            json.dump(done, open(OUT, 'w'))
            if r['kind'] == 'alt':
                print(f"alt {r['ca']} f{r['f']} s{r['seed']}: S cur/prev {r['S_cur']:+.2f}/{r['S_prev']:+.2f} "
                      f"shared b0/b1 {r['shared_b0']:.2f}/{r['shared_b1']:.2f} ({r['wall_s']} s)", flush=True)
    print('done', flush=True)


def analyse():
    d = list(json.load(open(OUT)).values())
    ref = json.load(open(os.path.join(PROOT, 'results', 'current', 'split_cause_test.json')))
    for r in d:
        if r['kind'] == 'test' and r['ca'] == 'identity':
            k = f"42_{r['ao_rho']:.2f}_1.0"
            print(f"identity check, A-only {r['ao_rho']:.2f}: ap_shared {r['ap_shared']:.4f} vs default {ref[k]['ap_shared']:.4f}")
    nm = [dict(r, ca='nmda', kind='test', dV0_med=r['dV0_pct'][2]) for r in ref.values()]
    print('\nTEST: shared synapses at w = 1, time above theta_p (s per 3 s) | open-branch median V (mV)')
    print('calcium     own synapses  | MD x0.75        | MD x1           | MD x1.25')
    for c in ('nmda', 'ca_ref-10', 'ca_ref-40'):
        for a in (1 / 3, 0.92):
            cells = []
            for m in (0.75, 1.0, 1.25):
                rs = [r for r in (nm if c == 'nmda' else d) if r['kind'] == 'test' and r['ca'] == c and abs(r['ao_rho'] - a) < 1e-6 and r['md_scale'] == m]
                cells.append(f"{np.mean([r['ap_shared'] for r in rs]):.2f} | {np.mean([r['dV0_med'] for r in rs]):5.1f}")
            print(f"{c:<11} {'strong' if a > 0.5 else 'weak':<13} | " + ' | '.join(cells))
    print('\nALT: 12-s blocks, 50 Hz, 10 seeds. mean +- sd; previous kept = S_prev > 0.5')
    alt = json.load(open(os.path.join(PROOT, 'results', 'current', 'alternation_experiment_canonical.json')))
    for f in (0.0, 0.25, 0.5):
        base = [v for v in alt.values() if v['gating'] == 'md' and v['overlap'] == f and v['L'] == 4]
        bc = [v['readout_end']['S_A' if v['readout_end_ctx'] == 0 else 'S_B'] for v in base]
        bp = [v['readout_end']['S_B' if v['readout_end_ctx'] == 0 else 'S_A'] for v in base]
        print(f"f {f} nmda (step 9): S cur {np.mean(bc):+.2f}  prev {np.mean(bp):+.2f}+-{np.std(bp):.2f}  kept {sum(x > 0.5 for x in bp)}/{len(bp)}")
        for c in ('ca_ref-10', 'ca_ref-40'):
            rs = [r for r in d if r['kind'] == 'alt' and r['ca'] == c and r['f'] == f]
            if not rs:
                continue
            g = lambda k: (np.nanmean([r[k] for r in rs]), np.nanstd([r[k] for r in rs]))
            print(f"f {f} {c}: S cur {g('S_cur')[0]:+.2f}  prev {g('S_prev')[0]:+.2f}+-{g('S_prev')[1]:.2f}  "
                  f"kept {sum(r['S_prev'] > 0.5 for r in rs)}/{len(rs)} | A-only b0 {g('Aonly_b0')[0]:.2f} b1 {g('Aonly_b1')[0]:.2f} | "
                  f"shared b0 {g('shared_b0')[0]:.2f} b1 {g('shared_b1')[0]:.2f}")


def plot():
    """figures/ca_driving_check.png: (a) mechanism test; (b) previous- and current-context recall vs overlap."""
    import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
    d = list(json.load(open(OUT)).values())
    ref = list(json.load(open(os.path.join(PROOT, 'results', 'current', 'split_cause_test.json'))).values())
    alt = json.load(open(os.path.join(PROOT, 'results', 'current', 'alternation_experiment_canonical.json')))
    cols = {'nmda': '#000000', 'ca_ref-10': '#0072B2', 'ca_ref-40': '#D55E00'}
    labs = {'nmda': "Yang: NMDA current (E = 0 mV)", 'ca_ref-10': 'E_Ca = +120 mV, matched at -10 mV',
            'ca_ref-40': 'E_Ca = +120 mV, matched at -40 mV'}
    fig, ax = plt.subplots(1, 3, figsize=(15, 4.4))
    ms = [0.75, 1.0, 1.25]
    for c in cols:
        rs = ref if c == 'nmda' else [r for r in d if r['kind'] == 'test' and r['ca'] == c]
        y = [np.mean([r['ap_shared'] for r in rs if r['ao_rho'] > 0.5 and r['md_scale'] == m]) for m in ms]
        e = [np.std([r['ap_shared'] for r in rs if r['ao_rho'] > 0.5 and r['md_scale'] == m]) for m in ms]
        ax[0].errorbar(ms, y, e, color=cols[c], marker='o', capsize=3, label=labs[c])
    ax[0].axhline(39.949 * 3.0 / 177.552, color='0.5', ls='--', lw=1)
    ax[0].set(xlabel='MD rate (× default)', ylabel='α_p of a weak shared synapse (s per 3 s)', xticks=ms,
              title='(a) strong own synapses, open branch: does a weak\nshared synapse still potentiate?', ylim=(-0.1, 3.2))
    ax[0].legend(frameon=False, fontsize=8, loc='center right')
    fs = [0.0, 0.25, 0.5]
    for j, (k, name) in enumerate((('S_prev', 'previous'), ('S_cur', 'current'))):
        for c in cols:
            ys, es = [], []
            for f in fs:
                if c == 'nmda':
                    base = [v for v in alt.values() if v['gating'] == 'md' and v['overlap'] == f and v['L'] == 4]
                    kk = (lambda v: 'S_B' if v['readout_end_ctx'] == 0 else 'S_A') if k == 'S_prev' else \
                         (lambda v: 'S_A' if v['readout_end_ctx'] == 0 else 'S_B')
                    v = [b['readout_end'][kk(b)] for b in base]
                else:
                    v = [r[k] for r in d if r['kind'] == 'alt' and r['ca'] == c and r['f'] == f]
                ys.append(np.mean(v)); es.append(np.std(v))
            ax[1 + j].errorbar(fs, ys, es, color=cols[c], marker='o', capsize=3, label=labs[c])
        ax[1 + j].axhline(0, color='0.7', lw=0.8)
        ax[1 + j].set(xlabel='input overlap f', ylabel=f'recall S of the {name} context', xticks=fs, ylim=(-0.4, 1.05),
                      title=f'({"bc"[j]}) {name} context, 12-s blocks, 10 seeds')
    for x in ax:
        x.spines[['top', 'right']].set_visible(False)
    fig.tight_layout()
    fp = os.path.join(PROOT, 'figures', 'ca_driving_check.png')
    fig.savefig(fp, dpi=150, facecolor='white'); print('saved', fp)


if __name__ == '__main__':
    if sys.argv[1] == 'run':
        run(int(sys.argv[2]) if len(sys.argv) > 2 else 38)
    elif sys.argv[1] == 'analyse':
        analyse()
    elif sys.argv[1] == 'plot':
        plot()
