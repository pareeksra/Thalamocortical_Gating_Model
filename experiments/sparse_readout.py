"""sparse_readout.py -- step 14 (2026-12-08): does a sparse readout widen the learned-gating window?

Learned gating (recall selectivity S after learning) shows only for readout drive <= ~15 Hz per synapse
when every synapse of the pattern fires (robustness_r4_readout.py: S 0.90 / 0.91 / 0.64 / 0.32 / 0.06 /
-0.12 at 5 / 10 / 15 / 20 / 30 / 50 Hz): above that an open gate makes any branch plateau. Yang
activated a subset of a pathway's synapses. Here a fixed random fraction q of each pattern's afferents
fires (context_circuit aff_active_frac), on the same learned weights (robustness_r4_readout_canonical_
learned.json, 7 seeds) and with the same readout protocol (plasticity frozen, balanced soma, each pattern
with each gate open, 5 s per presentation).

Prediction (written before running): the plateau of the open branch depends on the total drive, about
q x 20 synapses x rate, so S depends on q x rate: the window in per-synapse rate widens about 1/q (to
~30 Hz at q = 0.5, ~60 Hz at q = 0.25), but the window in total drive does not move. Before learning
S ~ 0 wherever the pattern evokes a response.

Result (2026-12-09, PLAN_robustness step 14): prediction wrong, sparse readout widens the window more than
1/q. S >= 0.8 at 5-10 Hz per synapse (q = 1), 10-80 Hz (q = 0.5), 40-80 Hz (q = 0.25); in total drive
100-200 Hz (q = 1) vs 100-800 Hz (q = 0.5). Before learning S <= 0.43 everywhere.

Run:     <py> -I experiments/sparse_readout.py run [n_workers]
Analyse: <py> -I experiments/sparse_readout.py analyse
Out:     results/current/sparse_readout.json, figures/sparse_readout.png
"""
import os, sys, json, time
import numpy as np
from concurrent.futures import ProcessPoolExecutor, as_completed
PROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path[:0] = [os.path.join(PROOT, 'model'), PROOT, os.path.join(PROOT, 'experiments')]
OUT = os.path.join(PROOT, 'results', 'current', 'sparse_readout.json')
LEARNED = os.path.join(PROOT, 'results', 'current', 'robustness_r4_readout_canonical_learned.json')
QS = [1.0, 0.5, 0.25]
RATES = [5.0, 10.0, 15.0, 20.0, 30.0, 40.0, 60.0, 80.0]
N_PAT = 20


def job(state, q, rate, seed, rho0, rho1):
    from brian2 import prefs
    prefs.codegen.target = 'cython'
    from context_circuit import run_context_protocol, BALANCED_SOMA_KW, BALANCED_SOMA_G_PV2SOMA
    from robustness_r4_learning import READ, S_from
    t0 = time.time()
    r = run_context_protocol([c for c, _ in READ], T=5.0, input_mode='patterns', overlap=0.0,
                             stim=[s for _, s in READ], plastic=False, rho_init_syn=(rho0, rho1), exc_rate=rate,
                             bap_source='soma', seed_val=seed, record_dend=True, aff_active_frac=q,
                             param_overrides={'gGABA_pv2soma': BALANCED_SOMA_G_PV2SOMA}, **BALANCED_SOMA_KW)
    rates = [t['pyr_hz'] for t in r['traj']]
    S, Sk = S_from(rates)
    return dict(state=state, q=q, rate=rate, seed=seed, rates=rates, S=S, S_k=Sk,
                plat=[[t['plat0'], t['plat1']] for t in r['traj']], wall_s=round(time.time() - t0, 1))


def key(state, q, rate, seed):
    return f'{state}_{q}_{rate}_{seed}'


def run(nw):
    learned = json.load(open(LEARNED))
    done = json.load(open(OUT)) if os.path.exists(OUT) else {}
    J = []
    for sd, (r0, r1) in sorted(learned.items()):
        n = len(r0)
        for q in QS:
            for x in RATES:
                J.append(('after', q, x, int(sd), r0, r1))
                J.append(('before', q, x, int(sd), [1 / 3] * n, [1 / 3] * n))
    J = [j for j in J if key(*j[:4]) not in done]
    print(len(J), 'jobs', flush=True)
    with ProcessPoolExecutor(nw, max_tasks_per_child=1) as ex:
        fs = {ex.submit(job, *j): j for j in J}
        for fu in as_completed(fs):
            r = fu.result(); done[key(r['state'], r['q'], r['rate'], r['seed'])] = r
            json.dump(done, open(OUT, 'w'))
    print('done', flush=True)


def table(d):
    out = {}
    for st in ('after', 'before'):
        for q in QS:
            row = []
            for x in RATES:
                rs = [r for r in d.values() if r['state'] == st and r['q'] == q and r['rate'] == x]
                S = [r['S'] for r in rs if r['S'] is not None and np.isfinite(r['S'])]
                resp = np.mean([max(r['rates']) for r in rs]) if rs else np.nan
                row.append((float(np.mean(S)) if S else np.nan, float(np.std(S)) if S else np.nan, float(resp)))
            out[(st, q)] = row
    return out


def analyse():
    d = json.load(open(OUT)); T = table(d)
    print('S (mean, and max soma rate Hz) by per-synapse readout rate', RATES)
    for (st, q), row in T.items():
        print(f'{st:<6} q {q:<4}: ' + '  '.join(f'{m:+.2f}({rr:.0f})' for m, s, rr in row))
    print('\nagainst total drive q*20*rate (Hz summed over active synapses), after learning:')
    for q in QS:
        print(f'q {q}: ' + '  '.join(f'{q * N_PAT * x:.0f}:{m:+.2f}' for x, (m, s, rr) in zip(RATES, T[('after', q)])))
    plot(T)


def plot(T):
    import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
    fig, ax = plt.subplots(1, 2, figsize=(11, 4.2), sharey=True)
    cols = {1.0: '#000000', 0.5: '#0072B2', 0.25: '#D55E00'}
    for q in QS:
        m = [v[0] for v in T[('after', q)]]; e = [v[1] for v in T[('after', q)]]
        mb = [v[0] for v in T[('before', q)]]
        for a, x in ((ax[0], RATES), (ax[1], [q * N_PAT * r for r in RATES])):
            a.errorbar(x, m, e, color=cols[q], marker='o', capsize=3, label=f'after, {int(q * N_PAT)} of 20 synapses active')
            a.plot(x, mb, color=cols[q], ls=':', marker='x', label=f'before, {int(q * N_PAT)} of 20')
    ax[0].set(xlabel='readout rate per active synapse (Hz)', ylabel='recall selectivity S', xscale='log',
              title='(a) against per-synapse rate')
    ax[1].set(xlabel='total readout drive (active synapses × rate, Hz)', xscale='log', title='(b) against total drive')
    for a in ax:
        a.axhline(0, color='0.7', lw=0.8); a.spines[['top', 'right']].set_visible(False)
    ax[0].legend(frameon=False, fontsize=7)
    fig.tight_layout()
    fp = os.path.join(PROOT, 'figures', 'sparse_readout.png'); fig.savefig(fp, dpi=150, facecolor='white'); print('saved', fp)


if __name__ == '__main__':
    if sys.argv[1] == 'run':
        run(int(sys.argv[2]) if len(sys.argv) > 2 else 38)
    elif sys.argv[1] == 'analyse':
        analyse()
