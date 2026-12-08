"""Unit tests for src/v2/plasticity.ContinuousYangUpdate (2026-12-07). Run: <py> -I tests/test_continuous_plasticity.py"""
import os, sys
import numpy as np
sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
from src.v2.plasticity import yang_synapse_update, ContinuousYangUpdate

rng = np.random.default_rng(0)
ok = True
# 1. one epoch from a fresh state == closed form
for _ in range(200):
    ad, ap, r0 = rng.uniform(0, 3), rng.uniform(0, 2) * rng.integers(0, 2), rng.uniform(0, 1)
    c = ContinuousYangUpdate([r0]); r = c.step([ad], [ap])[0]
    ref = yang_synapse_update(ad, ap, r0)['rho_new']
    ok &= abs(r - ref) < 1e-9
print('single epoch == closed form:', ok)
# 2. n constant epochs == one long epoch
ok2 = True
for _ in range(100):
    ad, ap, r0, n = rng.uniform(0, 1), rng.uniform(0, 0.6) * rng.integers(0, 2), rng.uniform(0, 1), int(rng.integers(2, 120))
    c = ContinuousYangUpdate([r0])
    for _ in range(n):
        r = c.step([ad], [ap])[0]
    ref = yang_synapse_update(n * ad, n * ap, r0)['rho_new']
    ok2 &= abs(r - ref) < 1e-9
print('n epochs == one long epoch:', ok2)
# 3. never driven: unchanged; commit on silence keeps the value
c = ContinuousYangUpdate([0.3, 0.7])
for _ in range(50):
    r = c.step([0, 0], [0, 0])
ok3 = np.allclose(r, [0.3, 0.7])
c = ContinuousYangUpdate([1 / 3])
for _ in range(100):
    r_drv = c.step([0.6], [0.0])[0]
r_after = c.step([0.0], [0.0])[0]
ok3 &= abs(r_after - r_drv) < 1e-12 and abs(r_after - yang_synapse_update(60.0, 0.0, 1 / 3)['rho_new']) < 1e-9
print('silent synapses unchanged; commit keeps the value:', ok3)
# 4. an ACTIVE synapse with no calcium crossings in some epochs stays pending (no reset)
c = ContinuousYangUpdate([1 / 3]); n = 0
for k in range(100):
    if k % 3 == 2:
        r = c.step([0.0], [0.0], active=[True])
    else:
        r = c.step([0.6], [0.0], active=[True]); n += 1
ok4 = abs(r[0] - yang_synapse_update(n * 0.6, 0.0, 1 / 3)['rho_new']) < 1e-9
r_end = c.step([0.0], [0.0], active=[False])[0]
ok4 &= abs(r_end - r[0]) < 1e-12 and c.W[0] == 0.0
print('active synapse with gaps stays pending; commits when input stops:', ok4)
# 5. commit() (context-switch rule): keeps the provisional value, then restarts from it, so
#    drive after a commit equals the closed form applied to the committed rho
c = ContinuousYangUpdate([1 / 3])
for _ in range(10):
    r = c.step([0.6], [0.0], active=[True])
rc = c.commit()
ok5 = abs(rc[0] - r[0]) < 1e-12 and c.W[0] == 0.0
r2 = c.step([0.0], [0.5], active=[True])[0]
ok5 &= abs(r2 - yang_synapse_update(0.0, 0.5, rc[0])['rho_new']) < 1e-9
print('commit keeps the value and restarts from it:', ok5)
sys.exit(0 if (ok and ok2 and ok3 and ok4 and ok5) else 1)
