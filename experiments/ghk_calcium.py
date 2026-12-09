"""ghk_calcium.py -- step 12 (2026-12-08): a GHK calcium flux, recalibrated to Yang Fig. 7b, then
the overlap results on the single cell and the network.

Steps 10-11: retention with shared inputs depends on the calcium model. Yang's Eq. 13 drives synaptic
calcium with the NMDA current, (0 mV - V); a linear calcium driving force (E_Ca - V) removed the
effect. Neither is the physical flux. With internal calcium ~0 the GHK flux through NMDA receptors is
proportional to V/(exp(V/k) - 1), k = RT/2F = 13.36 mV: ~|V| at hyperpolarised V, k at 0 mV, small
only well above 0 mV. It lies between the two: GHK(-5)/GHK(-10) = 0.84 (NMDA current 0.5, linear
E_Ca 0.96), GHK(-60)/GHK(-10) = 3.2 (6 and 1.4).

Calibration ('calib'): the calcium term becomes scale * V/(exp(V/k) - 1); thresholds, kappa and
everything else unchanged; one free parameter, scale. The Yang Fig. 7b protocol of
paper_comparison.py (30 s measured, closed form over 300 s, post 10 Hz, 3 seeds) at
scale in SCALES. Selection rule, fixed before running, against Yang Fig. 7b:
  disinhibited branch: LTD at 10 Hz (dw < -0.02) and LTP onset (first rate with dw > 0.02)
    close to 15 Hz (our canonical model; Yang: LTP at high rates);
  default inhibition (SOM ~31 Hz): no LTP up to 150 Hz, dw(50 Hz) close to -0.46 (Yang Fig. 7b,
    the value step 8 used);
  medium inhibition (SOM drive x0.6): LTP onset above the disinhibited one (threshold moves up).
  score = |onset - 15|/5 + |dw50 - (-0.46)|/0.2; scales that break a regime are rejected.
Validation ('validate', chosen scale): one-epoch mechanism test (as split_cause test); single-cell
alternation (12-s blocks, 50 Hz) at f = 0 / 0.25 / 0.5, 10 seeds; network alternation (amp MD loop,
12-s blocks) at f = 0.25 / 0.5, 5 seeds.

Prediction (written before running): a scale near 0.5-1 reproduces Fig. 7b. Because GHK keeps 84% of
the calcium between -10 and -5 mV, the step 10 collapse is weak: shared synapses mostly re-potentiate,
so the previous context is partly kept at f = 0.25 and lost at f = 0.5 in single cells, as with the
linear E_Ca model; the network follows the single cell. Gating and learning at f = 0 unchanged.

Result (2026-12-08, 324 + 100 runs): prediction HOLDS.
  Calibration: scale 1.0 (the unscaled flux) scores 0.03: free branch 0 / -0.36 / +0.63 / +1.48 at
  5 / 10 / 15 / 20 Hz, default inhibition dw(50 Hz) -0.47 and no LTP to 150 Hz, medium inhibition LTP
  from 150 Hz. 0.3-0.7 break a regime; 1.4 and 2.0 over-depress (-0.72). At hyperpolarised V the GHK
  flux tends to |V|, Yang's driving force, so his thresholds carry over unchanged.
  Test, shared synapses at w = 1 (MD x0.75 / x1 / x1.25): weak own 1.71 / 2.89 / 2.92 s, strong own
  2.80 / 2.93 / 2.94 s: no step-10 collapse.
  Single cell, S current / previous: f 0: 0.94 / 0.95 (kept 10/10); f 0.25: 0.91 / 0.50 (6/10);
  f 0.5: 0.85 / 0.01 (0/10). Network (amp loop): f 0.25: 0.91 / 0.45 +- 0.09; f 0.5: 0.92 / 0.01.
Run:     <py> -I experiments/ghk_calcium.py calib [n_workers]
         <py> -I experiments/ghk_calcium.py analyse_calib
         <py> -I experiments/ghk_calcium.py validate [n_workers] [scale]
         <py> -I experiments/ghk_calcium.py analyse
Out:     results/current/ghk_calcium.json
"""
import os, sys, json, time, functools
import numpy as np
from concurrent.futures import ProcessPoolExecutor, as_completed
PROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path[:0] = [os.path.join(PROOT, 'model'), PROOT, os.path.join(PROOT, 'experiments')]
OUT = os.path.join(PROOT, 'results', 'current', 'ghk_calcium.json')
SCALES = [0.3, 0.5, 0.7, 1.0, 1.4, 2.0]
RATES = [5, 10, 15, 20, 30, 40, 60, 80, 150]
SOM_SCALES = [0.6, 1.0]
CAL_SEEDS = [42, 43, 44]
SEEDS = list(range(42, 52))
NET_SEEDS = [42, 43, 44, 45, 46]


def job_calib(scale, rate, som_scale, seed):
    from brian2 import prefs
    prefs.codegen.target = 'cython'
    import context_circuit as CC
    from paper_comparison import som_kw, T_MEAS, T_PROTO
    from parameters import plasticity_params as pp
    tr = CC.run_context_protocol([0], T=T_MEAS, input_mode='always', exc_rate=float(rate), plastic=False,
                                 seed_val=seed, ca_drive=('ghk', scale), **som_kw(som_scale))['traj'][0]
    ykw = dict(sigma=float(pp['sigma']), tau=float(pp['tau']), gamma_d=float(pp['gamma_d']),
               gamma_p=float(pp['gamma_p']), w0=float(pp['w0']), w1=float(pp['w1']), rho_star=float(pp['rhoStar']))
    f = T_PROTO / T_MEAS
    out = dict(kind='calib', scale=scale, rate=rate, som_scale=som_scale, seed=seed, som=[tr['som0_hz'], tr['som1_hz']])
    for b in (0, 1):
        u = CC.yang_synapse_update(tr[f'ad{b}'] * f, tr[f'ap{b}'] * f, 1 / 3, **ykw)
        out[f'dw{b}'] = float(u['w_post'] - u['w_pre'])
    return out


def curves(d, scale):
    rows = [r for r in d.values() if isinstance(r, dict) and r.get('kind') == 'calib' and r['scale'] == scale]
    c = {}
    m = lambda rs, k: float(np.mean([r[k] for r in rs])) if rs else float('nan')
    c['free'] = [m([r for r in rows if r['rate'] == x], 'dw0') for x in RATES]
    for s in SOM_SCALES:
        c[f'inh{s}'] = [m([r for r in rows if r['rate'] == x and r['som_scale'] == s], 'dw1') for x in RATES]
    return c


def score(c):
    x = np.array(RATES, float)
    free, inh, med = np.array(c['free']), np.array(c['inh1.0']), np.array(c['inh0.6'])
    onset = x[free > 0.02].min() if np.any(free > 0.02) else np.inf
    ltd10 = free[RATES.index(10)] < -0.02
    inh_ltp = np.any(inh > 0.02)
    dw50 = float(np.interp(50, x, inh))
    med_on = x[med > 0.02].min() if np.any(med > 0.02) else np.inf
    ok = ltd10 and not inh_ltp and np.isfinite(onset) and med_on > onset
    s = abs(onset - 15) / 5 + abs(dw50 + 0.46) / 0.2
    return dict(onset=float(onset), ltd10=bool(ltd10), inh_ltp=bool(inh_ltp), dw50=dw50, med_onset=float(med_on),
                ok=bool(ok), score=float(s) if ok else float('inf'))


def job_test(scale, seed, ao_rho, md_scale):
    import ca_driving_check as C
    C.CA['ghk'] = ('ghk', scale)
    r = C.job_test('ghk', seed, ao_rho, md_scale)
    return dict(r, kind='test', scale=scale)


def job_alt(scale, seed, f):
    import ca_driving_check as C
    C.CA['ghk'] = ('ghk', scale)
    r = C.job_alt('ghk', seed, f)
    return dict(r, kind='alt', scale=scale)


def job_net(scale, f, seed):
    import network_circuit as NC
    NC.run_network_protocol = functools.partial(NC.run_network_protocol, ca_drive=('ghk', scale))
    import network_alternation as NA
    r = NA._job('amp', f, 4, seed)
    r.pop('ep', None)
    return dict(r, kind='net', scale=scale)


def _pool(jobs, nw, done):
    with ProcessPoolExecutor(nw, max_tasks_per_child=1) as ex:
        fs = {ex.submit(j[0], *j[1:]): j for j in jobs}
        for fu in as_completed(fs):
            j = fs[fu]
            try:
                r = fu.result()
            except Exception as e:
                print(j[0].__name__, j[1:], 'ERROR', repr(e), flush=True); continue
            done[key(j)] = r
            json.dump(done, open(OUT, 'w'))
            if r['kind'] in ('alt', 'net'):
                print(r['kind'], j[1:], {k: round(r[k], 2) for k in ('S_cur', 'S_prev', 'S_current', 'S_previous') if k in r}, flush=True)


def key(j):
    return '_'.join(str(x) for x in (j[0].__name__,) + tuple(j[1:]))


def load():
    return json.load(open(OUT)) if os.path.exists(OUT) else {}


def calib(nw):
    done = load()
    J = [(job_calib, sc, r, ss, sd) for sc in SCALES for r in RATES for ss in SOM_SCALES for sd in CAL_SEEDS]
    J = [j for j in J if key(j) not in done]
    print(f'{len(J)} calibration jobs, {nw} workers', flush=True)
    _pool(J, nw, done)
    print('done', flush=True)


def analyse_calib():
    d = load()
    ref = json.load(open(os.path.join(PROOT, 'results', 'current', 'paper_comparison.json')))
    print('reference (NMDA current, canonical): see paper_comparison; free LTP onset 15 Hz, dw(50 Hz, SOM 31 Hz) ~ -0.46')
    best = None
    for sc in SCALES:
        c = curves(d, sc); s = score(c)
        print(f"scale {sc}: free {np.round(c['free'], 2).tolist()}")
        print(f"          inh x1.0 {np.round(c['inh1.0'], 2).tolist()}  inh x0.6 {np.round(c['inh0.6'], 2).tolist()}")
        print(f"          onset {s['onset']} Hz, LTD@10 {s['ltd10']}, inhibited LTP {s['inh_ltp']}, dw50 {s['dw50']:.2f}, "
              f"medium onset {s['med_onset']} -> {'OK' if s['ok'] else 'rejected'} score {s['score']:.2f}")
        if s['ok'] and (best is None or s['score'] < best[1]):
            best = (sc, s['score'])
    print('chosen scale:', best)
    if best:
        d['chosen_scale'] = best[0]; json.dump(d, open(OUT, 'w'))


def validate(nw, scale):
    done = load()
    J = [(job_test, scale, s, a, m) for s in SEEDS for a in (1 / 3, 0.92) for m in (0.75, 1.0, 1.25)]
    J += [(job_alt, scale, s, f) for f in (0.0, 0.25, 0.5) for s in SEEDS]
    J += [(job_net, scale, f, s) for f in (0.25, 0.5) for s in NET_SEEDS]
    J = [j for j in J if key(j) not in done]
    print(f'{len(J)} validation jobs at scale {scale}, {nw} workers', flush=True)
    _pool(J, nw, done)
    print('done', flush=True)


def analyse():
    d = load(); sc = d.get('chosen_scale')
    print('chosen scale', sc)
    rows = [r for k, r in d.items() if isinstance(r, dict) and r.get('scale') == sc]
    print('\nTEST: shared synapses at w = 1, time above theta_p (s per 3 s), MD x0.75 / x1 / x1.25')
    for a in (1 / 3, 0.92):
        v = [np.mean([r['ap_shared'] for r in rows if r['kind'] == 'test' and abs(r['ao_rho'] - a) < 1e-6 and r['md_scale'] == m])
             for m in (0.75, 1.0, 1.25)]
        print(f"  own synapses {'strong' if a > 0.5 else 'weak'}: " + ' / '.join(f'{x:.2f}' for x in v))
    print('\nSINGLE CELL, 12-s blocks, 50 Hz, 10 seeds: S current / previous (kept = previous > 0.5)')
    for f in (0.0, 0.25, 0.5):
        rs = [r for r in rows if r['kind'] == 'alt' and r['f'] == f]
        if rs:
            print(f"  f {f}: {np.mean([r['S_cur'] for r in rs]):+.2f} / {np.mean([r['S_prev'] for r in rs]):+.2f} "
                  f"+- {np.std([r['S_prev'] for r in rs]):.2f}  kept {sum(r['S_prev'] > 0.5 for r in rs)}/{len(rs)} | "
                  f"shared b0 {np.nanmean([r['shared_b0'] for r in rs]):.2f} b1 {np.nanmean([r['shared_b1'] for r in rs]):.2f}")
    print('\nNETWORK (amp MD loop), 12-s blocks, 5 seeds: S current / previous')
    for f in (0.25, 0.5):
        rs = [r for r in rows if r['kind'] == 'net' and r['overlap'] == f]
        if rs:
            print(f"  f {f}: {np.mean([r['S_current'] for r in rs]):+.2f} / {np.mean([r['S_previous'] for r in rs]):+.2f} "
                  f"+- {np.std([r['S_previous'] for r in rs]):.2f}  per seed {[round(r['S_previous'], 2) for r in rs]}")


def plot():
    """figures/ghk_calcium.png: (a) Yang Fig. 7b with GHK calcium vs Yang's; (b, c) recall vs overlap."""
    import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
    import paper_comparison as P
    d = load(); sc = d['chosen_scale']
    ref = P.analyse_v2(json.load(open(os.path.join(PROOT, 'results', 'current', 'paper_comparison.json'))))
    c = curves(d, sc)
    fig, ax = plt.subplots(1, 3, figsize=(15, 4.4))
    for name, col, yv, xv in (('disinhibited', '#009E73', c['free'], RATES), ('SOM drive ×0.6', '#E69F00', c['inh0.6'], RATES),
                              ('SOM drive ×1 (31 Hz)', '#D55E00', c['inh1.0'], RATES)):
        ax[0].plot(xv, yv, color=col, marker='o', label=f'GHK: {name}')
    for k, col in (('disinhibited (MD on)', '#009E73'), ('SOM drive x0.6', '#E69F00'), ('SOM drive x1.0', '#D55E00')):
        ax[0].plot(ref[k]['rates'], ref[k]['dw'], color=col, ls='--', lw=1, alpha=0.8)
    ax[0].plot([], [], color='0.4', ls='--', label="Yang's calcium (dashed)")
    ax[0].axhline(0, color='0.7', lw=0.8); ax[0].set_xscale('log')
    ax[0].set(xlabel='presynaptic rate (Hz)', ylabel='Δw after 300 s', title=f'(a) Yang Fig. 7b, GHK calcium (scale {sc})')
    ax[0].legend(frameon=False, fontsize=8)
    alt = json.load(open(os.path.join(PROOT, 'results', 'current', 'alternation_experiment_canonical.json')))
    net = json.load(open(os.path.join(PROOT, 'results', 'current', 'network_alternation.json')))
    fs = [0.0, 0.25, 0.5]
    rows = [r for r in d.values() if isinstance(r, dict) and r.get('scale') == sc]
    for j, (cur, name) in enumerate(((False, 'previous'), (True, 'current'))):
        a = ax[1 + j]
        y = []
        for f in fs:
            base = [v for v in alt.values() if v['gating'] == 'md' and v['overlap'] == f and v['L'] == 4]
            y.append([b['readout_end'][('S_A' if b['readout_end_ctx'] == 0 else 'S_B') if cur else
                                       ('S_B' if b['readout_end_ctx'] == 0 else 'S_A')] for b in base])
        a.errorbar(fs, [np.mean(v) for v in y], [np.std(v) for v in y], color='k', marker='o', capsize=3, label="cell, Yang's calcium")
        y = [[r['S_cur' if cur else 'S_prev'] for r in rows if r['kind'] == 'alt' and r['f'] == f] for f in fs]
        a.errorbar(fs, [np.mean(v) for v in y], [np.std(v) for v in y], color='#0072B2', marker='o', capsize=3, label='cell, GHK calcium')
        fn = [0.25, 0.5]
        y = [[v['S_current' if cur else 'S_previous'] for v in net.values() if v['gating'] == 'amp' and v['overlap'] == f and v['L'] == 4] for f in fn]
        a.errorbar(np.array(fn) + 0.01, [np.mean(v) for v in y], [np.std(v) for v in y], color='k', ls='--', marker='s', capsize=3, label="network, Yang's calcium")
        y = [[r['S_current' if cur else 'S_previous'] for r in rows if r['kind'] == 'net' and r['overlap'] == f] for f in fn]
        a.errorbar(np.array(fn) + 0.01, [np.mean(v) for v in y], [np.std(v) for v in y], color='#0072B2', ls='--', marker='s', capsize=3, label='network, GHK calcium')
        a.axhline(0, color='0.7', lw=0.8)
        a.set(xlabel='input overlap f', ylabel=f'recall S of the {name} context', xticks=fs, ylim=(-0.3, 1.05),
              title=f'({"bc"[j]}) {name} context, 12-s blocks')
        if j == 0:
            a.legend(frameon=False, fontsize=8)
    for x in ax:
        x.spines[['top', 'right']].set_visible(False)
    fig.tight_layout()
    fp = os.path.join(PROOT, 'figures', 'ghk_calcium.png')
    fig.savefig(fp, dpi=150, facecolor='white'); print('saved', fp)


if __name__ == '__main__':
    if sys.argv[1] == 'calib':
        calib(int(sys.argv[2]) if len(sys.argv) > 2 else 38)
    elif sys.argv[1] == 'analyse_calib':
        analyse_calib()
    elif sys.argv[1] == 'validate':
        d = load()
        sc = float(sys.argv[3]) if len(sys.argv) > 3 else d['chosen_scale']
        validate(int(sys.argv[2]) if len(sys.argv) > 2 else 38, sc)
    elif sys.argv[1] == 'analyse':
        analyse()
    elif sys.argv[1] == 'plot':
        plot()
