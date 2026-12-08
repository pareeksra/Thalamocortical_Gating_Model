"""
inhibited_weakening.py -- does the inhibited branch weaken with longer learning? (2026-12-07)

Open mismatch (Yang Fig. 7c, PAPER_COMPARISON.md): after learning, Yang's activated synapses
onto INHIBITED branches weaken; ours stay at w = 1 (rho 0.333) after the standard 8 x 3 s per
context. Fig. 7b on our circuit (paper_comparison.py, 300 s, post 10 Hz) says they should
weaken given time: with the other channel's SOM at 31 Hz, dw = -0.33 at 40 Hz, -0.59 at 60 Hz,
-0.66 at 80 Hz input.

Protocol (canonical model, 'patterns' mode, overlap 0, 3-s epochs, bAPs Poisson 10 Hz):
learn A in context A for T s, then B in context B for T s; frozen readout at 10 Hz/synapse
(experiments/readout.py). T per context in {24, 60, 150, 300} s, learning input 50 Hz (Yang
Fig. 7) and 80 Hz (our alternation runs), 5 seeds (42-46). Per epoch: mean rho of A and B on
each branch; SOM rate per channel.
Measures: rho_inh = A on branch 1 at the end of A (A's inhibited branch), and B on branch 0 at
the end of B; rho_free; retention of A during B (A silent); S at the end.

Prediction (written before running): rho_inh falls with T, roughly following Fig. 7b's
300-s values: at T = 300 s, w ~0.55 (rho ~0.18) at 50 Hz and w ~0.35 (rho ~0.12) at 80 Hz;
at T = 24 s it stays ~0.33. rho_free saturates at 0.93 within ~10 s. A is retained during B
(silent inputs, ret ~1). S stays >= 0.85 and may rise slightly as the inhibited branch weakens.

Result 1 (2026-12-07, 40 runs): prediction WRONG. rho_inh = 0.333 (w = 1.00) at every T up to
300 s, at 50 and 80 Hz; rho_free 0.93, ret_A 1.000, S 0.93. Likely cause (PLAN_robustness,
"bAP calcium and epoch length"): Eqs. 32-35 give switching probabilities for ONE continuous
protocol; applied every 3 s they let synapses re-consolidate, erasing slow drift. Depression on
the inhibited branch is slow drift; Fig. 7b applies one 300-s update.
Follow-up (argument 'epoch'): 300 s per context at 50 Hz with the update applied every
EP = 3, 30 or 300 s (one update per context), 5 seeds. Prediction: w_inh 1.00 / ~0.8 / ~0.55
(Fig. 7b at 300 s); rho_free ~0.93 and A retained (silent during B) at every EP; S >= 0.9.
Result 2 (2026-12-07, 15 runs, 300 s per context at 50 Hz): prediction HOLDS.
  update every 3 s: w_inh 1.00 / 1.00 (A / B); every 30 s: 0.96 / 0.99; once per context (300 s):
  0.48 +- 0.07 / 0.60 (Fig. 7b predicts ~0.54). rho_free 0.93 / 0.92 / 0.90; ret_A 1.000 at every
  epoch length; S 0.93 / 0.93 / 0.96. So Yang Fig. 7c (inhibited branch weakens) is reproduced
  when the plasticity update covers the protocol as Yang's Eqs. 32-35 assume; the 3-s update
  step erases slow depression. Gating and retention with silent inputs do not depend on it.
Result 3 (2026-12-07, 40 runs, argument 'continuous'; plasticity carried across epochs):
  w_inh at 24/60/150/300 s = 1.00/0.96/0.88/0.81 (50 Hz), 0.96/0.87/0.79/0.74 (80 Hz);
  rho_free 0.92, ret_A 1.000, S 0.93-0.95. Weaker than one 300-s update (0.48) because the
  falling weight lowers its own NMDA calcium: with the conductance frozen, w_inh 0.46 (alpha_d
  constant); free, alpha_d falls ~10x (results/current/feedback_diag.json).
Run:     <py> -I experiments/inhibited_weakening.py run [n_workers]
         <py> -I experiments/inhibited_weakening.py epoch [n_workers]
Analyse: <py> -I experiments/inhibited_weakening.py analyse
Out:     results/current/inhibited_weakening{,_summary}.json, figures/inhibited_weakening.png
"""
import os, sys, json, time
import numpy as np
from concurrent.futures import ProcessPoolExecutor, as_completed
PROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path[:0] = [os.path.join(PROOT, 'model'), PROOT, os.path.join(PROOT, 'experiments')]
CONT = 'continuous' in sys.argv[1:]   # plasticity_update='continuous' (2026-12-07 fix); _continuous outputs
OUT = os.path.join(PROOT, 'results', 'current', 'inhibited_weakening' + ('_continuous' if CONT else '') + '.json')
T_CTX = [24, 60, 150, 300]          # seconds of learning per context
RATES = [50.0, 80.0]
SEEDS = [42, 43, 44, 45, 46]
EP = 3.0


def _job(T, rate, seed, ep=EP):
    from brian2 import prefs
    prefs.codegen.target = 'cython'
    from context_circuit import run_context_protocol
    from readout import readout_S
    t0 = time.time()
    n = int(round(T / ep))
    r = run_context_protocol([0] * n + [1] * n, T=ep, input_mode='patterns', overlap=0.0,
                             exc_rate=rate, seed_val=seed, plasticity_update='continuous' if CONT else 'epoch')
    tr = r['traj']
    A, B = np.array(r['idx_A']), np.array(r['idx_B'])
    R0 = np.array([t['rho0_syn'] for t in tr]); R1 = np.array([t['rho1_syn'] for t in tr])
    traj = dict(A_b0=R0[:, A].mean(1).tolist(), A_b1=R1[:, A].mean(1).tolist(),
                B_b0=R0[:, B].mean(1).tolist(), B_b1=R1[:, B].mean(1).tolist(),
                som0=[t['som0_hz'] for t in tr], som1=[t['som1_hz'] for t in tr])
    ro = readout_S(tr[-1]['rho0_syn'], tr[-1]['rho1_syn'], 0.0, seed)
    return dict(T=T, rate=rate, seed=seed, ep=ep, n_ep=n, traj=traj,
                rho_free_A=traj['A_b0'][n - 1], rho_inh_A=traj['A_b1'][n - 1],
                rho_free_B=traj['B_b1'][-1], rho_inh_B=traj['B_b0'][-1],
                ret_A=traj['A_b0'][-1] / traj['A_b0'][n - 1], A_b1_end=traj['A_b1'][-1],
                S=ro['S'], S_A=ro['S_A'], S_B=ro['S_B'], read_rates=ro['rates'],
                som_inh_during_A=float(np.mean(traj['som1'][:n])), wall_s=round(time.time() - t0, 1))


def key(T, rate, s):
    return f'T{T}_r{rate:g}_s{s}'


def run(nw):
    done = json.load(open(OUT)) if os.path.exists(OUT) else {}
    J = [(T, r, s) for T in sorted(T_CTX, reverse=True) for r in RATES for s in SEEDS]   # longest first
    J = [j for j in J if key(*j) not in done]
    print(f'{len(J)} jobs ({len(done)} done), {nw} workers', flush=True)
    with ProcessPoolExecutor(max_workers=nw, max_tasks_per_child=1) as ex:
        futs = {ex.submit(_job, *j): j for j in J}
        for fu in as_completed(futs):
            j = futs[fu]
            try:
                r = fu.result()
            except Exception as e:
                print(key(*j), 'ERROR', repr(e), flush=True); continue
            done[key(*j)] = r
            json.dump(done, open(OUT, 'w'))
            print(f"{key(*j):<16} free {r['rho_free_A']:.3f} inh {r['rho_inh_A']:.3f} (B inh {r['rho_inh_B']:.3f}) "
                  f"ret {r['ret_A']:.3f} S {r['S']:+.2f} ({r['wall_s']} s)", flush=True)
    print('done', flush=True)


EPOCHS = [3.0, 30.0, 300.0]
OUT_EP = OUT.replace('.json', '_epoch.json')


def run_epoch(nw):
    done = json.load(open(OUT_EP)) if os.path.exists(OUT_EP) else {}
    J = [(300, 50.0, s, ep) for ep in sorted(EPOCHS, reverse=True) for s in SEEDS]
    J = [j for j in J if f'ep{j[3]:g}_s{j[2]}' not in done]
    print(f'{len(J)} epoch jobs, {nw} workers', flush=True)
    with ProcessPoolExecutor(max_workers=nw, max_tasks_per_child=1) as ex:
        futs = {ex.submit(_job, *j): j for j in J}
        for fu in as_completed(futs):
            j = futs[fu]
            try:
                r = fu.result()
            except Exception as e:
                print(j, 'ERROR', repr(e), flush=True); continue
            done[f'ep{j[3]:g}_s{j[2]}'] = r
            json.dump(done, open(OUT_EP, 'w'))
            print(f"ep {j[3]:g} s{j[2]}: free {r['rho_free_A']:.3f} inh {r['rho_inh_A']:.3f} (B inh {r['rho_inh_B']:.3f}) "
                  f"ret {r['ret_A']:.3f} S {r['S']:+.2f} ({r['wall_s']} s)", flush=True)
    print('epoch print', flush=True)
    print(f"{'epoch':>6} | {'rho_free':>8} {'w_inh A':>8} {'w_inh B':>8} | {'ret_A':>6} | S")
    for ep in EPOCHS:
        rs = [r for r in done.values() if r['ep'] == ep]
        if rs:
            m = lambda k: np.mean([r[k] for r in rs]); sd = lambda k: np.std([r[k] for r in rs])
            print(f"{ep:6g} | {m('rho_free_A'):8.3f} {3 * m('rho_inh_A'):5.2f}±{3 * sd('rho_inh_A'):.2f} {3 * m('rho_inh_B'):8.2f} | "
                  f"{m('ret_A'):6.3f} | {m('S'):+.2f}±{sd('S'):.2f}  (n={len(rs)})")
    print('done', flush=True)


def analyse():
    d = json.load(open(OUT))
    rows = {}
    print(f"{'rate':>5} {'T/ctx':>6} | {'rho_free':>8} {'rho_inh A':>10} {'rho_inh B':>10} {'w_inh':>6} | {'ret_A':>6} | {'S':>11} | SOM inh")
    for rate in RATES:
        for T in T_CTX:
            rs = [r for r in d.values() if r['T'] == T and r['rate'] == rate]
            if not rs:
                continue
            m = lambda k: float(np.mean([r[k] for r in rs])); sd = lambda k: float(np.std([r[k] for r in rs]))
            row = dict(n=len(rs), rho_free=m('rho_free_A'), rho_inh_A=m('rho_inh_A'), rho_inh_A_sd=sd('rho_inh_A'),
                       rho_inh_B=m('rho_inh_B'), ret_A=m('ret_A'), S=m('S'), S_sd=sd('S'), som_inh=m('som_inh_during_A'))
            row['w_inh'] = 3 * (row['rho_inh_A'] + row['rho_inh_B']) / 2
            rows[f'r{rate:g}_T{T}'] = row
            print(f"{rate:5.0f} {T:6d} | {row['rho_free']:8.3f} {row['rho_inh_A']:6.3f}±{row['rho_inh_A_sd']:.3f} {row['rho_inh_B']:10.3f} "
                  f"{row['w_inh']:6.2f} | {row['ret_A']:6.3f} | {row['S']:+.2f}±{row['S_sd']:.2f} | {row['som_inh']:.1f}")
    json.dump(rows, open(OUT.replace('.json', '_summary.json'), 'w'), indent=1)

    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    fig, ax = plt.subplots(1, 3, figsize=(16, 4.4))
    cols = {50.0: '#0B62A4', 80.0: '#C2510B'}
    Tmax = max(T_CTX)
    for rate, c in cols.items():
        rs = [r for r in d.values() if r['T'] == Tmax and r['rate'] == rate]
        if rs:
            n = rs[0]['n_ep']; t = np.arange(1, 2 * n + 1) * EP
            for k, ls, lab in (('A_b0', '-', 'A on its branch'), ('A_b1', '--', 'A on the inhibited branch'),
                               ('B_b1', '-', None), ('B_b0', '--', None)):
                y = 3 * np.mean([r['traj'][k] for r in rs], 0)
                ax[0].plot(t, y, ls, color=c, lw=1.6 if k.startswith('A') else 0.8,
                           label=f'{rate:.0f} Hz: {lab}' if lab else None)
    ax[0].axvline(Tmax, color='0.6', lw=0.8); ax[0].text(Tmax / 2, 3.05, 'context A', ha='center', fontsize=8)
    ax[0].text(1.5 * Tmax, 3.05, 'context B', ha='center', fontsize=8)
    ax[0].set(xlabel='time (s)', ylabel='mean w', ylim=(0, 3.2), title=f'Weights over {Tmax} s per context (thin: pattern B)')
    ax[0].legend(fontsize=7, frameon=False, loc='center right')
    for rate, c in cols.items():
        Ts = [T for T in T_CTX if f'r{rate:g}_T{T}' in rows]
        ax[1].errorbar(Ts, [3 * rows[f'r{rate:g}_T{T}']['rho_inh_A'] for T in Ts],
                       yerr=[3 * rows[f'r{rate:g}_T{T}']['rho_inh_A_sd'] for T in Ts], fmt='o-', color=c, capsize=3,
                       label=f'{rate:.0f} Hz input')
        ax[2].errorbar(Ts, [rows[f'r{rate:g}_T{T}']['S'] for T in Ts], yerr=[rows[f'r{rate:g}_T{T}']['S_sd'] for T in Ts],
                       fmt='o-', color=c, capsize=3, label=f'{rate:.0f} Hz input')
    ax[1].axhline(1.0, color='0.7', ls=':', lw=1); ax[1].set(xscale='log', xlabel='learning time per context (s)',
        ylabel='w on the inhibited branch', ylim=(0, 1.15), title='Does the inhibited branch weaken? (start w = 1)')
    ax[2].set(xscale='log', xlabel='learning time per context (s)', ylabel='gating selectivity S (10 Hz readout)',
              ylim=(0, 1.05), title='Learned gating')
    for a in ax:
        a.spines[['top', 'right']].set_visible(False)
    ax[1].legend(frameon=False); ax[2].legend(frameon=False)
    fig.suptitle('Yang Fig. 7c: weakening on the inhibited branch with longer learning (canonical model, 5 seeds)', fontsize=11)
    fig.tight_layout()
    fp = os.path.join(PROOT, 'figures', 'inhibited_weakening' + ('_continuous' if CONT else '') + '.png')
    fig.savefig(fp, dpi=150, facecolor='white'); print('saved', fp)


if __name__ == '__main__':
    if sys.argv[1] == 'run':
        run(int(sys.argv[2]) if len(sys.argv) > 2 else 38)
    elif sys.argv[1] == 'epoch':
        run_epoch(int(sys.argv[2]) if len(sys.argv) > 2 else 15)
    else:
        analyse()
