"""som10.py -- step 13 (2026-12-08): SOM at Yang's ~10 Hz, with dendritic inhibition recalibrated.

The canonical model needs SOM at ~30 Hz (6 pA bias + 60 Hz x 2 nS Poisson drive) against Yang's ~10 Hz.
The 2026-11-01 audit found that, with desynchronised SOM, gating follows the mean inhibitory conductance
(~ N g rate tau): one seed at 10 Hz gated with gGABA (SOM -> dendrite, per spike) 6-12 nS against the
canonical 4 nS. The remaining gap is our dendrite's weaker shunting (audit P6).

Stages:
  'rate'   SOM rate vs its Poisson drive som_bg_E_hz (MD off channel, 3 s, 3 seeds); E* = drive for 10 Hz.
  'calib'  at E*, gGABA in G_GRID nS, specificity_test.measure (gating over 8 x 3 s, frozen S as Yang
           Fig. 5, learning A then B and the 10-Hz recall readout S_learn, retention), seeds 42-51.
           Selection rule (fixed before running): the smallest gGABA with all 10 seeds gated (rho_free >
           0.8 and rho_inh < 0.45), mean S >= 0.85 and mean S_learn >= 0.85.
  'validate' at (E*, g*): measure over 20 seeds (42-61, the R2 seed count); Yang Fig. 7b regimes
           (paper_comparison protocol, SOM drive x0.6 / x1 relative to E*, 3 seeds); alternation
           (12-s blocks, 50 Hz) at f = 0 / 0.25 / 0.5, 10 seeds, with the recall readout.
Prediction (before running): E* ~ 30-35 Hz; g* ~ 8-12 nS (mean conductance about as at 30 Hz x 4 nS);
gating, S, S_learn, Fig. 7b regimes and alternation as in the canonical model.

Result (2026-12-09, PLAN_robustness step 13): E* = 30.8 Hz; g* = 8 nS (6 nS at the edge, 4 nS 7/10). At 8 nS,
20 seeds 19/20 gated, S 0.89, S_learn 0.88; Fig. 7b default inhibition no LTP to 150 Hz (Delta w ~ -0.55 at
40-60 Hz), disinhibited as canonical; x0.6 (SOM 4 Hz) LTP from 30-40 Hz. Alternation S current / previous:
f 0.25 0.67 / 0.71, f 0.5 0.11 / 0.08 (canonical 0.90 / 0.95, 0.92 / 0.83). Prediction holds for gating and
learning, fails for alternation with shared inputs. Not made canonical.

Run:     <py> -I experiments/som10.py rate|calib|validate [n_workers]
Analyse: <py> -I experiments/som10.py analyse | plot
Out:     results/current/som10.json, figures/som10.png
"""
import os, sys, json, time
import numpy as np
from concurrent.futures import ProcessPoolExecutor, as_completed
PROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path[:0] = [os.path.join(PROOT, 'model'), PROOT, os.path.join(PROOT, 'experiments')]
OUT = os.path.join(PROOT, 'results', 'current', 'som10.json')
E_GRID = [15, 20, 25, 30, 35, 40, 45, 50]
G_GRID = [4, 6, 8, 10, 12, 16]
TARGET_HZ = 10.0


def load():
    return json.load(open(OUT)) if os.path.exists(OUT) else {}


def kw_for(E, g):
    from brian2 import nS
    return dict(som_bg_E_hz=float(E), vip2som_scale=0.25, param_overrides={'gGABA': float(g) * nS})


def job_rate(E, seed):
    from brian2 import prefs
    prefs.codegen.target = 'cython'
    from context_circuit import run_context_protocol
    tr = run_context_protocol([0], T=3.0, input_mode='always', exc_rate=50.0, plastic=False,
                              vip2som_scale=0.25, som_bg_E_hz=float(E), seed_val=seed)['traj'][0]
    return dict(kind='rate', E=E, seed=seed, som_off=tr['som1_hz'], som_on=tr['som0_hz'], vip_on=tr['vip0_hz'])


def job_measure(E, g, seed):
    from specificity_test import measure
    r = measure(kw_for(E, g), seed)
    return dict(r, kind='measure', E=E, g=g)


def job_v2(E, g, rate, som_scale, seed):
    from brian2 import prefs
    prefs.codegen.target = 'cython'
    from context_circuit import run_context_protocol, yang_synapse_update
    from paper_comparison import T_MEAS, T_PROTO
    from parameters import plasticity_params as pp
    kw = kw_for(E * som_scale, g)
    tr = run_context_protocol([0], T=T_MEAS, input_mode='always', exc_rate=float(rate), plastic=False,
                              seed_val=seed, som_bias_pA=6.0, som_bg_nS=2.0, **kw)['traj'][0]
    ykw = dict(sigma=float(pp['sigma']), tau=float(pp['tau']), gamma_d=float(pp['gamma_d']),
               gamma_p=float(pp['gamma_p']), w0=float(pp['w0']), w1=float(pp['w1']), rho_star=float(pp['rhoStar']))
    f = T_PROTO / T_MEAS
    out = dict(kind='v2', E=E, g=g, rate=rate, som_scale=som_scale, seed=seed, som=[tr['som0_hz'], tr['som1_hz']])
    for b in (0, 1):
        u = yang_synapse_update(tr[f'ad{b}'] * f, tr[f'ap{b}'] * f, 1 / 3, **ykw)
        out[f'dw{b}'] = float(u['w_post'] - u['w_pre'])
    return out


def job_alt(E, g, f, seed):
    from brian2 import prefs
    prefs.codegen.target = 'cython'
    import context_circuit as CC
    from alternation_experiment import schedule
    from readout import readout_S
    kw = kw_for(E, g); ov = kw.pop('param_overrides')

    def run(*a, **c):
        o = {**ov, **(c.pop('param_overrides', None) or {})}
        return CC.run_context_protocol(*a, param_overrides=o, **{**kw, **c})
    sch = schedule(4)
    r = run(sch, T=3.0, input_mode='patterns', overlap=f, inhibition=True, seed_val=seed)
    rho0 = r['traj'][-1]['rho0_syn']; rho1 = r['traj'][-1]['rho1_syn']; last = sch[-1]
    ro = readout_S(rho0, rho1, f, seed, run=run)
    return dict(kind='alt', E=E, g=g, f=f, seed=seed, S_cur=ro['S_A' if last == 0 else 'S_B'],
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
            done[key(j)] = r; json.dump(done, open(OUT, 'w'))
    print('stage done', flush=True)


def e_star(d):
    pts = sorted((E, np.mean([r['som_off'] for r in d.values() if isinstance(r, dict) and r.get('kind') == 'rate' and r['E'] == E]))
                 for E in E_GRID)
    xs, ys = np.array([p[0] for p in pts]), np.array([p[1] for p in pts])
    return float(np.interp(TARGET_HZ, ys, xs)), pts


def gated(r):
    return r['rho_free'] > 0.8 and r['rho_inh'] < 0.45


def g_star(d, E):
    rows = []
    for g in G_GRID:
        rs = [r for r in d.values() if isinstance(r, dict) and r.get('kind') == 'measure' and r['g'] == g and abs(r['E'] - E) < 1e-9
              and r['seed'] < 52]                       # the rule is applied to the calibration seeds 42-51 only
        if not rs:
            continue
        ok = sum(gated(r) for r in rs) == len(rs) and np.nanmean([r['S'] for r in rs]) >= 0.85 and \
             np.nanmean([r['S_learn'] for r in rs]) >= 0.85
        rows.append((g, rs, ok))
    chosen = next((g for g, _, ok in rows if ok), None)
    return chosen, rows


def analyse():
    d = load()
    E, pts = e_star(d)
    print('SOM rate (MD-off channel) vs Poisson drive:', [(p[0], round(p[1], 1)) for p in pts], '-> E* =', round(E, 1))
    gs, rows = g_star(d, d.get('E_star', E))
    for g, rs, ok in rows:
        m = lambda k: np.nanmean([r[k] for r in rs])
        print(f"g {g:>2} nS: gated {sum(gated(r) for r in rs)}/{len(rs)} free {m('rho_free'):.3f} inh {m('rho_inh'):.3f} "
              f"S {m('S'):+.2f} S_learn {m('S_learn'):+.2f} ret {m('ret_A'):.3f} SOM on/off {np.mean([r['som_A'][0] for r in rs]):.1f}/"
              f"{np.mean([r['som_A'][1] for r in rs]):.1f} {'OK' if ok else ''}")
    print('chosen g* =', gs, '(stored:', d.get('g_star'), ')')
    vs = [r for r in d.values() if isinstance(r, dict) and r.get('kind') == 'measure' and r.get('validate')]
    if vs:
        print('validated at g =', sorted({r['g'] for r in vs}), 'nS')
        m = lambda k: np.nanmean([r[k] for r in vs])
        print(f"VALIDATE 20 seeds: gated {sum(gated(r) for r in vs)}/{len(vs)} free {m('rho_free'):.3f} inh {m('rho_inh'):.3f} "
              f"S {m('S'):+.2f} S_learn {m('S_learn'):+.2f} ret {m('ret_A'):.3f}")
    v2 = [r for r in d.values() if isinstance(r, dict) and r.get('kind') == 'v2']
    if v2:
        rates = sorted({r['rate'] for r in v2})
        fr = [np.mean([r['dw0'] for r in v2 if r['rate'] == x]) for x in rates]
        print('Fig 7b disinhibited:', dict(zip(rates, np.round(fr, 2))))
        for s in (0.6, 1.0):
            v = [np.mean([r['dw1'] for r in v2 if r['rate'] == x and r['som_scale'] == s]) for x in rates]
            som = np.mean([r['som'][1] for r in v2 if r['som_scale'] == s])
            print(f'Fig 7b SOM drive x{s} (SOM {som:.1f} Hz):', dict(zip(rates, np.round(v, 2))))
    al = [r for r in d.values() if isinstance(r, dict) and r.get('kind') == 'alt']
    for f in (0.0, 0.25, 0.5):
        rs = [r for r in al if r['f'] == f]
        if rs:
            print(f"alternation f {f}: S cur {np.mean([r['S_cur'] for r in rs]):+.2f} prev {np.mean([r['S_prev'] for r in rs]):+.2f}"
                  f" +- {np.std([r['S_prev'] for r in rs]):.2f} kept {sum(r['S_prev'] > 0.5 for r in rs)}/{len(rs)}")


def plot():
    import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
    d = load(); E, gs = d['E_star'], d['g_star']
    fig, ax = plt.subplots(1, 4, figsize=(17, 4))
    _, pts = e_star(d)
    ax[0].plot([p[0] for p in pts], [p[1] for p in pts], 'o-', color='k')
    ax[0].axhline(TARGET_HZ, color='C3', ls=':'); ax[0].axvline(E, color='C3', ls=':')
    ax[0].set_xlabel('SOM Poisson drive (Hz, × 2 nS)'); ax[0].set_ylabel('SOM rate, MD-off channel (Hz)')
    ax[0].set_title(f'(a) drive for 10 Hz: {E:.1f} Hz (canonical 60 → 31 Hz)', fontsize=9.5)
    _, rows = g_star(d, E); gg = [g for g, _, _ in rows]
    for k, c, lab in (('S', 'C0', 'S'), ('S_learn', 'C3', 'S_learn')):
        ax[1].plot(gg, [np.nanmean([r[k] for r in rs]) for _, rs, _ in rows], 'o-', color=c, label=lab)
    for g, rs, ok in rows:
        ax[1].text(g, 1.02, f'{sum(gated(r) for r in rs)}/{len(rs)}', ha='center', fontsize=8)
    ax[1].axvline(gs, color='C3', ls=':'); ax[1].axhline(0.85, color='0.7', ls=':')
    ax[1].set_ylim(0.5, 1.07); ax[1].set_xlabel('gGABA, SOM → dendrite per spike (nS)'); ax[1].legend(fontsize=8)
    ax[1].set_title(f'(b) calibration, seeds 42-51 (gated n/10): g* = {gs} nS', fontsize=9.5)
    v2 = [r for r in d.values() if isinstance(r, dict) and r.get('kind') == 'v2']
    rates = sorted({r['rate'] for r in v2})
    pc = json.load(open(os.path.join(PROOT, 'results', 'current', 'paper_comparison_summary.json')))['v2']
    ax[2].plot(rates, [np.mean([r['dw0'] for r in v2 if r['rate'] == x]) for x in rates], 'o-', color='C2', label='disinhibited')
    for sc, c in ((0.6, 'C1'), (1.0, 'C3')):
        som = np.mean([r['som'][1] for r in v2 if r['som_scale'] == sc])
        ax[2].plot(rates, [np.mean([r['dw1'] for r in v2 if r['rate'] == x and r['som_scale'] == sc]) for x in rates],
                   'o-', color=c, label=f'SOM drive ×{sc} ({som:.0f} Hz)')
    for nm, c in (('disinhibited (MD on)', 'C2'), ('SOM drive x0.6', 'C1'), ('SOM drive x1.0', 'C3')):
        ax[2].plot(pc[nm]['rates'], pc[nm]['dw'], '--', color=c, alpha=0.5, lw=1)
    ax[2].plot([], [], 'k--', alpha=0.5, lw=1, label='canonical (SOM 31 Hz, 4 nS)')
    ax[2].set_xscale('log'); ax[2].axhline(0, color='0.8', lw=0.8); ax[2].legend(fontsize=7)
    ax[2].set_xlabel('presynaptic rate (Hz)'); ax[2].set_ylabel('Δw over 300 s')
    ax[2].set_title('(c) Yang Fig. 7b protocol', fontsize=9.5)
    al = [r for r in d.values() if isinstance(r, dict) and r.get('kind') == 'alt']
    # canonical: alternation_experiment (continuous update, L = 4 = 12-s blocks, 10 seeds), readout summary
    cs = json.load(open(os.path.join(PROOT, 'results', 'current', 'alternation_experiment_canonical_continuous_readout_summary.json')))
    F = [0.0, 0.25, 0.5]
    for k, ck, ls, mk in (('S_cur', 'S_current', '-', 'o'), ('S_prev', 'S_previous', '--', 's')):
        nm = 'current' if k == 'S_cur' else 'previous'
        ax[3].errorbar(F, [cs[f'md_f{f}_L4'][ck][0] for f in F], [cs[f'md_f{f}_L4'][ck][1] for f in F], ls=ls, marker=mk,
                       color='k', capsize=3, label=f'canonical (SOM 31 Hz, 4 nS): {nm}')
        ax[3].errorbar(F, [np.mean([r[k] for r in al if r['f'] == f]) for f in F], [np.std([r[k] for r in al if r['f'] == f]) for f in F],
                       ls=ls, marker=mk, color='C3', capsize=3, label=f'SOM 10 Hz, {gs} nS: {nm}')
    ax[3].axhline(0.5, color='0.8', ls=':'); ax[3].set_xticks(F); ax[3].legend(fontsize=7)
    ax[3].set_xlabel('input overlap f'); ax[3].set_ylabel('recall S (10 seeds)')
    ax[3].set_title('(d) A/B alternation, 12-s blocks, 50 Hz', fontsize=9.5)
    for a in ax:
        a.spines[['top', 'right']].set_visible(False)
    fig.tight_layout(); f = os.path.join(PROOT, 'figures', 'som10.png'); fig.savefig(f, dpi=150); print('saved', f)


if __name__ == '__main__':
    st, nw = sys.argv[1], (int(sys.argv[2]) if len(sys.argv) > 2 else 38)
    if st == 'rate':
        pool([(job_rate, E, s) for E in E_GRID for s in (42, 43, 44)], nw)
        d = load(); d['E_star'] = e_star(d)[0]; json.dump(d, open(OUT, 'w')); print('E* =', d['E_star'])
    elif st == 'calib':
        E = load()['E_star']
        pool([(job_measure, E, g, s) for g in G_GRID for s in range(42, 52)], nw)
        d = load(); d['g_star'] = g_star(d, E)[0]; json.dump(d, open(OUT, 'w')); print('g* =', d['g_star'])
    elif st == 'validate':
        d = load(); E, g = d['E_star'], d['g_star']
        if g is None:
            print('no gGABA passed the rule; nothing to validate'); sys.exit(0)
        J = [(job_measure, E, g, s) for s in range(52, 62)]          # + seeds 42-51 from calib = 20 seeds
        J += [(job_v2, E, g, x, sc, s) for x in (5, 10, 15, 20, 30, 40, 60, 80, 150) for sc in (0.6, 1.0) for s in (42, 43, 44)]
        J += [(job_alt, E, g, f, s) for f in (0.0, 0.25, 0.5) for s in range(42, 52)]
        pool(J, nw)
        d = load()
        for k, r in d.items():
            if isinstance(r, dict) and r.get('kind') == 'measure' and r['g'] == g and abs(r['E'] - E) < 1e-9:
                r['validate'] = True
        json.dump(d, open(OUT, 'w'))
    elif st == 'analyse':
        analyse()
    elif st == 'plot':
        plot()
