"""Run: <py> -I experiments/feedback_diag.py   (step 8b, PLAN_robustness).
Diagnostic (2026-12-07): is the 0.81 vs 0.48 gap feedback of the falling weight on NMDA calcium?
Continuous update, 300 s per context at 50 Hz; 'free' = normal, 'frozen' = conductance held at the
initial rho while the plasticity state is tracked. Records alpha_d/alpha_p of A's synapses on the
inhibited branch (branch 1) per epoch during context A."""
import sys, os, json
P = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path[:0] = [os.path.join(P, 'model'), P]
from concurrent.futures import ProcessPoolExecutor
import numpy as np

def job(mode, seed):
    from brian2 import prefs; prefs.codegen.target = 'cython'
    import src.v2.plasticity as PL, context_circuit as CC
    log = []
    class Probe(PL.ContinuousYangUpdate):
        def step(self, ad, ap, active=None):
            out = super().step(ad, ap, active)
            log.append(dict(ad=np.asarray(ad).tolist(), ap=np.asarray(ap).tolist(), prov=out.tolist()))
            if mode == 'frozen':
                return np.full_like(out, 1 / 3)
            return out
    CC.ContinuousYangUpdate = Probe
    n = 100
    r = CC.run_context_protocol([0] * n + [1] * n, T=3.0, input_mode='patterns', overlap=0.0, exc_rate=50.0,
                                seed_val=seed, plasticity_update='continuous', ca_drive='nmda')
    A = np.array(r['idx_A'])
    b1 = log[1::2]   # calls alternate branch 0, branch 1 each epoch
    ad_inh = [float(np.mean(np.array(x['ad'])[A])) for x in b1[:n]]
    ap_inh = [float(np.mean(np.array(x['ap'])[A])) for x in b1[:n]]
    w_end_A = 3 * float(np.mean(np.array(b1[n - 1]['prov'])[A]))
    return dict(mode=mode, seed=seed, ad_inh=ad_inh, ap_inh=ap_inh, w_inh_endA=w_end_A,
                sum_ad=float(np.sum(ad_inh)), sum_ap=float(np.sum(ap_inh)))

if __name__ == '__main__':
    J = [(m, s) for m in ('free', 'frozen') for s in (42, 43)]
    with ProcessPoolExecutor(4, max_tasks_per_child=1) as ex:
        res = list(ex.map(job, *zip(*J)))
    json.dump(res, open(os.path.join(P, 'results', 'current', 'feedback_diag.json'), 'w'))
    for r in res:
        a = r['ad_inh']
        print(f"{r['mode']:<6} s{r['seed']}: w_inh end of A {r['w_inh_endA']:.2f} | alpha_d per 3 s: first 10 epochs {np.mean(a[:10]):.3f}, "
              f"last 10 {np.mean(a[-10:]):.3f} | total {r['sum_ad']:.1f} s (alpha_p total {r['sum_ap']:.2f} s)")
