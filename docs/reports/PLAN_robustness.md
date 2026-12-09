# Plan — making the model robust before more A/B context work (2026-11-04)

PI guidance (2026-11-04): the A/B context experiments are fine, but **first make the
model robust**. Gaps G1–G5 are defined in `docs/reports/MODEL_STATUS_2026-11-04.md`.
No new mechanisms are added here. The work consists of decisions, re-runs, sensitivity
checks and tests.

**Robust** means: the headline conclusions do not depend on
- the random seed,
- the integration step,
- one finely tuned parameter value,
- an unchecked mismatch with the papers.

Any regression must be caught automatically.

## R1. Choose the canonical synapse (blocks everything below; closes G1)

| option | learned weight scales | consequence |
|---|---|---|
| current | AMPA only (0.4 nS × w) | learning has no effect on which branch plateaus |
| Yang 2016 | NMDA (w × 2.5 nS), AMPA off | learning changes branch output, as in Yang Fig. 7 |

**Done when:** the PI agrees on one. `context_circuit` defaults are switched to it, or
it is passed everywhere, and the old synapse is kept as an option for comparison.

## R2. Numerical robustness (G5)

Already established for the current synapse: dt-converged, bit-identical rebuilds,
reproducible per seed across processes.

**To do for the chosen synapse:**
- dt check (0.1 vs 0.05 ms);
- headline gating with 20 seeds.

**Pass:** dt changes ρ by less than 0.01; at least 19/20 seeds gate (r1 > 0.65,
r0 < 0.5, ratio ≥ 2).

## R3. Parameter sensitivity (G3)

One parameter at a time, at ×0.5, ×0.75, ×1.25 and ×1.5, 5 seeds each. Parameters:
- gNMDA, gLDend_pyr, gGABA, tauGABA, coupling;
- SOM bias (rate), MD rate, gAMPA_vip, p_vip2som;
- weight_bg_pv + gGABA_pv (moved together, because they form a ridge);
- soma background.

Metrics:
1. Branch gating after learning (r1, r0, ratio).
2. Gating selectivity S from soma firing at the default wiring (Fig. 5 protocol).
3. Retention, idle-inputs-silent vs inputs-always-on (forgetting 2×2).

**Pass:** at ±25% every metric keeps its qualitative conclusion: gated, S > 0.5, and
silent inputs retain while active inputs erase. Parameters that fail at ±25% are listed
as **knife-edge** and reported to the PI. Each one gets either a justification from the
papers or a documented caveat.

Rough cost: ~12 parameters × 4 levels × 5 seeds ≈ 240 runs per metric, about 25–40 min
each locally.

## R4. Quantitative agreement with the papers (G3)

Put our numbers next to the published ones, with a stated tolerance:
- V1 dendritic I/O half-activation vs Yang's g½ = 5.56(4 + g_inh);
- V2 LTP threshold;
- V3 branch ratio;
- V4 MD→interneuron rates vs Zhang;
- Fig. 2 plateau threshold and S;
- Supp. Fig. 1 gating of NMDA vs AMPA.

**Decision for the PI:** refit the dendrite to Yang's shunting, or keep it and document
the ~1.5× gGABA difference. Every remaining mismatch gets a one-line explanation.

## R5. Regression tests (G5)

Freeze the R2–R4 numbers as automated tests with tolerances, in
`tests/test_replication.py` with a fast default and a `--slow` mode. Retire or fix
`experiments/validate_model.py` and the stale assertion in
`tests/test_postsynaptic_calcium.py`.

**Pass:** one command reports all replications PASS or FAIL.

## Then: A/B context experiments on the robust model

Re-run, using the existing scripts:
- forgetting 2×2;
- overlap;
- alternation;
- MD→PV retention;
- recall test (learning frozen, branch response measured);

with the chosen synapse and 10+ seeds.

## Order and estimate

R1 (decision) → R2 (~30 min) → R3 (~2–3 h compute) → R4 (~1 h) → R5 (~1 h). Then the
A/B re-runs (~2 h). Everything runs locally.

---

## Results (2026-11-05 to 2026-11-10)

### R1 — done
`context_circuit(synapse='yang')` is the default: the weight scales NMDA, AMPA input is
off, and ρ starts at 1/3. `synapse='ampa'` is the old synapse; the 11 scripts behind
earlier results pin it, and it is verified bit-identical to the previous commit.

### R2 — pass (`experiments/robustness_r2.py`)

| check | criterion | result |
|---|---|---|
| gating, seeds 42–61 | ≥ 19/20 | **20/20**: ρ_free 0.928 (0.927–0.928), ρ_inh 0.298 (0.288–0.309), ratio ≈ 3.1 |
| dt 0.1 vs 0.05 ms | Δρ < 0.01 | pass, max 0.0089 |
| balanced-soma preset | 5–15 Hz, CV ≥ 0.7 | pass: 9.3–12.8 Hz, CV 0.92–1.44 |

### R3 — mostly pass, two caveats (`experiments/robustness_r3.py`, `figures/robustness_r3.png`)
12 parameters × {0.5, 0.75, 1.25, 1.5} × 5 seeds (245 runs).

- **Gating ratio, gating selectivity S and retention with silent inputs hold at ±25% for
  11 of 12 parameters.** Most also hold at ±50%.
  - Failures at ×0.5 only: gNMDA (no LTP at all), MD→VIP weight (MD cannot silence SOM),
    dendritic leak (ρ_free 0.61).
  - Retention with silent inputs is 0.999–1.000 everywhere.
  - S stays 0.80–0.98, except where gating itself fails.
- **Knife-edge: the SOM bias current.**
  - The default 21.32 pA sits just above SOM rheobase. ×0.75 silences SOM (no gating);
    ×1.25 raises it from 30 to 76 Hz.
  - Expressed as a rate, gating holds from about 15 Hz (audit) to 112 Hz. The fragility
    is in how SOM's baseline rate is set (a noiseless bias near threshold), not in the
    gating mechanism.
  - To fix or document.
- **Not robust: "inhibition erases a memory whose inputs stay active".** With the Yang
  synapse, retention with active inputs ranges 0.40–1.00 across parameters (baseline 0.68).
  - It reaches ≈ 1.0 with more NMDA, more input, or less or shorter inhibition.
  - The audit's 32–38% erasure was a property of the old synapse. It must not be claimed
    for the canonical model.

### R4 — learning creates gating, given the right readout drive
- **First test failed** (`experiments/robustness_r4_learning.py`). The weights aligned as in
  Yang (A → own branch 0.925, other 0.31), but with a 50 Hz readout, S after learning was
  −0.05 ± 0.12.
- **Diagnosis 1 rejected the shunting hypothesis** (`robustness_r4_shunting.py`).
  - Scaling gGABA ×1.5 or ×2 gives S_after only 0.08 or 0.10.
  - Branch voltages show why: with the wrong gate open, the learned branch is held down
    (plateau 7%), but the open, weakly connected branch plateaus 98% of the time.
- **Diagnosis 2 confirmed a readout-drive window** (`robustness_r4_readout.py`,
  `figures/robustness_r4_readout.png`). Same learned weights, readout rate swept; Yang
  synapse, 7 seeds:

| readout rate | S before learning | S after learning | pattern A: own gate / other gate (after) |
|---|---|---|---|
| 5 Hz | (cell silent) | **0.86 ± 0.10** | 5.1 / 0.4 Hz |
| 10 Hz | (cell silent) | **0.89 ± 0.09** | 9.3 / 0.5 Hz |
| 15 Hz | −0.14 | **0.75 ± 0.14** | 10.6 / 1.3 Hz |
| 20 Hz | −0.09 | 0.27 | 11.0 / 5.6 Hz |
| 30 Hz | −0.06 | 0.10 | |
| 50 Hz | −0.05 | −0.06 | |

  At equal total drive (before learning at about 2.8× the rate, since w rises from 1 to
  about 2.8 on the learned branch), S goes from ≈ −0.1 to 0. That is **Yang Fig. 7d,e:**
  no gate preference before learning, strong pathway-specific gating after. Above about
  20 Hz, an open gate makes even a weak branch plateau, so learning cannot show.
- **Contrast: the old AMPA-only synapse** (`robustness_r4_readout.py ampa`, 10 seeds).
  S after learning is −0.27 / +0.33 / 0.00 / −0.07 at 5 / 10 / 15 / 20 Hz, with output
  rates of 0.3–1.5 Hz at the low rates, so nothing is learned functionally. This confirms
  the choice of synapse.
- **Gap G1 is closed for the canonical synapse, within a readout regime.** Readout
  drive must be ≤ 15 Hz per synapse (20 synapses). This should be stated with every
  functional claim.

### SOM knife-edge — fixed (`experiments/som_baseline_fix.py`, `figures/som_baseline_fix.png`)
- **Fix (calibration only):** a sub-rheobase bias (6 pA) plus independent Poisson
  excitation on every SOM cell (60 Hz × 2 nS). SOM stays at ≈ 30 Hz, now fluctuation-driven
  and irregular. `SOM_NOISY_KW`, canonical since 2026-11-10.
- **Test:** 5 seeds per point, 10 at baseline. Metrics: gating, S, retention with silent
  inputs, S after learning (10 Hz readout), SOM rate.

| SOM drive parameter | ×0.5 | ×0.75 | ×1.25 | ×1.5 |
|---|---|---|---|---|
| bias, old bias-only (21.32 pA) | SOM 0 Hz, fail | **SOM 0 Hz, fail** | 76 Hz, pass | 112 Hz, pass |
| bias, noisy | 23.5 Hz, pass | 27.0, pass | 34.9, pass | 40.0, pass |
| Poisson rate, noisy | 9.6 Hz, fail | 19.4, pass | 42.8, pass | 55.2, pass |
| Poisson weight, noisy | 4.5 Hz, fail | 17.1, pass | 42.3, pass | 53.1, pass |

  Baseline noisy: 10/10 gated, S 0.92, S after learning 0.90. **No knife-edge at ±25%.**
- **Side finding:** retention with active inputs is bimodal in SOM rate. It is ≈ 1.0 for
  SOM ≤ 27 Hz and ≈ 0.4 for SOM ≥ 35 Hz, which explains R3's 0.40–1.00 spread.

### bAP calcium and epoch length — found and fixed
Found while freezing Yang Fig. 7b as a test (`tests/test_replication.py` S3).

- **Problem 1, bAP calcium was 5× Yang's in-vivo value.**
  - The bAP calcium transient peaked exactly at θ_d. Yang's Methods scale it by 0.2 in
    vivo so that "the weights of non-activated synapses do not change substantially".
  - At ×1.0, bAPs alone (10 Hz) depress an idle synapse: Δw −0.70 over Yang's 300-s
    protocol at 0–2 Hz input. Yang shows no change.
- **Problem 2, the epoch update hid this.** Yang's Eqs. 32–35 give switching probabilities
  for one continuous protocol. We apply them every T = 3 s, which lets each synapse
  re-consolidate between epochs. Strong drive is unaffected: 300 s of LTP in one update vs
  3-s epochs gives 0.914 vs 0.925. Slow drift is erased (`experiments/epoch_length_check.py bap1`):
  - silent-input retention over 24 s: 1.00 at T = 1.5 s → 0.80 at T = 24 s;
  - after a 300-s idle phase: 0.998 / 0.18 / 0.12 in 3 / 30 / 300-s epochs.
  - So "silent inputs retain" was an artefact of T.
- **Fix: bAP calcium ×0.2** (Yang's value; `bap_ca_scale`, canonical with the Yang synapse).
  Canonical model (`epoch_length_check.py`):
  - silent-input retention 1.000 for every T from 1.5 to 24 s;
  - 300-s idle phase 1.000 in 3 / 30 / 300-s epochs;
  - gating holds for every T (ρ_free 0.92–0.94; ρ_inh 0.33, or 0.27–0.32 at T = 24 s).
- **Unchanged:** retention with *active* inputs stays parameter- and T-dependent
  (0.33–0.96). It is not a robust claim.

### Canonical model (2026-11-10)
The default of `run_context_protocol`:
- Yang NMDA-plastic synapse;
- noisy SOM baseline;
- bAP calcium ×0.2.

Earlier results are reproduced bit-identically through pins:
- `synapse='ampa'` for the 11 pre-2026-11-04 scripts;
- `som_baseline='bias', bap_ca_scale=1.0` for R2–R4 and `som_baseline_fix.py`.

R2/R3 take the argument `canonical`.

| check | canonical result |
|---|---|
| R2 gating, 20 seeds | **20/20**, ρ_free 0.928 (0.927–0.928), ρ_inh 0.333 (0.331–0.333), ratio 2.8. Re-run at VIP→SOM ×0.25 (2026-11-11): **20/20**, identical ρ; dt and balanced-soma checks pass (soma 8.8–11.5 Hz, CV 0.96–1.38) |
| Yang Fig. 7b at ×0.25 (2026-11-11) | the same three regimes and threshold shift. The free branch's own SOM is 0.9 Hz instead of 0.0, so LTP near threshold is smaller (+0.17 at 15 Hz, +1.05 at 20 Hz; ×1: +0.66, +1.52); the inhibited curves are unchanged |
| R2 dt 0.1 vs 0.05 ms | max Δρ 0.00014 |
| R2 balanced soma | 9.3–11.8 Hz, CV 0.96–1.38 |
| Yang Fig. 7b, 300 s | free: no change ≤ 5 Hz, LTD 10 Hz, LTP ≥ 15 Hz; SOM 13 Hz: LTP only from 150 Hz; SOM 31/60 Hz: no LTP to 150 Hz. All three of Yang's regimes and the threshold shift (`docs/reports/PAPER_COMPARISON.md`) |
| V1 dendrite g½ vs Yang | within 12% for g_inh 0–10 nS (slope 4.5 vs 5.56) |
| R3 sensitivity (canonical, +SOM drive params, +learning) | **No knife-edge at ±25%** across 14 parameters (gating 5/5, S 0.81–0.97, silent retention 1.000, S_learn 0.51–0.94 at 10 Hz readout; baseline S 0.93, S_learn 0.88). The weakest points at ±25%: gLDend ×0.75 (S_learn 0.51) and gNMDA ×1.5 (S_learn 0.52). Failures only at ×0.5 of gNMDA, gLDend, md_rate, gAMPA_vip, som_bg_E_hz and som_bg_nS. ret_always 0.42–1.00, not robust (VIP→SOM ×1: `robustness_r3_canonical_vip1*`) |
| R3 re-run at VIP→SOM ×0.25 (2026-11-11) | **No knife-edge at ±25%** (gating 5/5 everywhere, S 0.84–0.99, silent retention 1.000, S_learn 0.64–0.95; baseline S 0.93, S_learn 0.89). The weakest points improve: gLDend ×0.75 and gNMDA ×1.5 both go from 0.51/0.52 to 0.64. md_rate ×0.75 (≈19 Hz) passes: S_learn 0.88. Failures still only at ×0.5 of the same six parameters: gNMDA, gLDend (2/5), md_rate, gAMPA_vip, som_bg_E_hz (1/5), som_bg_nS. ret_always 0.42–1.00 (`robustness_r3_canonical*.json`, `figures/robustness_r3_canonical.png`) |

### R5 — regression tests (`tests/test_replication.py`)
One command, one PASS/FAIL line per check, exit code 0 only if all pass.

| tier | checks | time | canonical result |
|---|---|---|---|
| fast | F1–F6: SOM rate and ±25% drive window, V1 g½, gating, silent retention, Fig. 5 S, audit and plasticity unit tests | ~1 min, 8 cores | **11/11 PASS** (canonical, 2026-11-10) |
| `--slow` | adds S1–S5: learning creates gating, dt, Fig. 7b regimes, MD control, 300-s idle phase as one epoch | ~8 min, 10 cores | **19/19 PASS** at VIP→SOM ×0.25 with S4 at MD 0/25/40 Hz, 456 s on 11 cores, 2026-11-11 (S1 S_learn 0.91, 0.95, 0.82; S3 60 Hz free +1.74, inhibited −0.68; S4 VIP 35.8 Hz, SOM own/other 0.4/31.3 Hz, PV 2/51/97 Hz; S5 1.000); log `results/current/test_replication_canonical.log`. Earlier runs: ×1, 19/19 in 466 s (S1 0.92, 0.93, 0.81); ×0.25 with S4 still pinned to ×1 at MD 20 Hz, 19/19 in 483 s (`test_replication_canonical_s4md20.log`) |

`experiments/validate_model.py` (stale, last 4/6) has been retired to `archive/`. The
stale assertion in `tests/test_postsynaptic_calcium.py` had already been fixed (16/16).
All seven test files pass.

### A/B re-runs on the canonical model (2026-11-10; re-run at VIP→SOM ×0.25 on 2026-11-11)
The tables show the ×0.25 numbers. The ×1 outputs are kept as `*_canonical_vip1*`; where a
value changed by more than 0.05 the ×1 value is given in brackets.
10 seeds (42–51) each; recall = S at a 10 Hz readout with plasticity frozen
(`experiments/readout.py`). The scripts take the argument `canonical`; outputs are
`results/current/*_canonical*` and `figures/*_canonical.png`.

**Retention 2×2** (`retention_md_context.py canonical`): context A learned, then 24 s of context B.

| A's branch during B | A's inputs silent | A's inputs active |
|---|---|---|
| disinhibited | 1.000 (`neither`) | 1.000 (`inputonly`) |
| inhibited | 1.000 (`both`) | **0.69 ± 0.26** (`inhibonly`): bimodal, 6/10 seeds erased to ≈ 0.42, 4/10 keep ≥ 0.97 |

- Silent inputs retain perfectly. That is now a genuine result, not an epoch artefact (see above).
- Erasure by inhibition with active inputs is partial and seed-dependent. With the old AMPA
  synapse it was 0.35 in 5/5 seeds. It is not a robust claim.

**Overlap** (`overlap_experiment.py canonical`): learn A, then learn B, which shares a fraction f of A's synapses.

| f | MD gating: S_A after A | S_A after B (old memory) | S_B (new memory) | ρ retention of A (shared) | no gating: all S |
|---|---|---|---|---|---|
| 0 | 0.95 | **0.93** | 0.92 | 1.000 (—) | ≈ 0 (−0.11 to 0.04) |
| 0.25 | 0.93 | 0.49 (0.38) | 0.92 | 0.86 (0.42) | ≈ 0 |
| 0.5 | 0.90 | 0.03 | 0.90 | 0.71 (0.42) | ≈ 0 |
| 0.75 | 0.91 | −0.18 | 0.60 | 0.70 (0.60) | ≈ 0 |
| 1.0 | 0.94 | −0.28 | 0.36 (0.30) | 0.75 (0.75) | ≈ 0 |

- MD gating is necessary for any recall. Without it, S ≈ 0 at every f.
- It protects the old memory only for disjoint patterns. From f = 0.5 the shared synapses
  move to B's branch, and recall of A is lost or reversed. Unique synapses keep ρ = 1.000,
  but that is not enough to read A out.

**Alternation** (`alternation_experiment.py canonical`): 32 × 3-s epochs, alternating A/B in
blocks of L epochs; recall at the end of the run.

| f | L = 1: current / previous | L = 4: current / previous |
|---|---|---|
| 0 | 0.94 / 0.95 | 0.94 / 0.95 |
| 0.25 | 0.63 / 0.50 (×1: 0.51 / 0.38) | **0.91 / 0.90** |
| 0.5 | 0.28 / 0.12 | 0.82 / 0.11 ± 0.25 (×1: 0.52 ± 0.46) |
| 0.75 | 0.06 / −0.01 | 0.46 / −0.14 |
| 1.0 | 0.02 / −0.05 | 0.10 / −0.16 |
| no gating (L = 4) | — | ≈ 0 at f = 0, 0.5, 1 |

- Both contexts are recalled for f ≤ 0.25 with blocks of 4 epochs (12 s).
- One-epoch blocks are worse: the shared synapses never settle on either branch.
- At high overlap the older pattern prefers the wrong branch. This confirms the per-pattern
  analysis in `PLAN_alternation.md` with a functional readout.

**MD→PV arm** (`retention_pv_arm.py canonical`): MD→PV gain ×0–×3 in 'always' mode.
- PV rises 7 → 220 Hz and suppresses the soma (pinned bAP: 12.7 → 0 Hz on B's context).
- Retention of A barely moves: 0.81 → 0.76 with pinned bAPs, 0.87 → 0.77 with somatic bAPs.
  The same seeds erase at every gain.
- In context mode it is 1.000.
- So the PV arm controls output gain, not what is stored. With the old synapse PV slightly
  *reduced* erasure (0.39 → 0.46); both effects are small.

**Effect of VIP→SOM ×0.25 on the A/B results.**
- **Retention 2×2 and the MD→PV arm:** identical within 0.002 at every seed. Retention
  depends on the inhibited branch, where the VIP channel is silent, so the VIP→SOM weight
  does not enter.
- **Overlap:** recall is slightly better, by 0.01–0.11.
- **Alternation:**
  - L = 1 at f = 0.25 improves (0.63 / 0.50 vs 0.51 / 0.38).
  - L = 4 at f = 0.5, previous context: 0.11 ± 0.25, against 0.52 ± 0.46 at ×1. It is
    high-variance in both runs and was not a claim.
- **Conclusions unchanged:**
  - silent inputs retain;
  - erasure under inhibition with active inputs is partial and seed-dependent;
  - MD gating protects only disjoint patterns, or ≤ 25% overlap with 12-s blocks;
  - the PV arm sets output gain, not storage.

### Step 1 — branch specificity of the MD→VIP→SOM→dendrite channels (G2, 2026-11-10)
`experiments/specificity_test.py`, `results/current/specificity_test{,_summary}.json`,
`figures/specificity_test.png`.
- Method: each stage is mixed from specific to uniform with total drive held constant.
  5 seeds per level. Pass = gating 5/5, S > 0.5 and S_learn > 0.5 (as in R3).
- New model option `som2dend_cross`.
- Prediction, written beforehand: about 25% cross-talk tolerated at each stage.

| stage mixed | tolerated | fails at | how it fails |
|---|---|---|---|
| SOM → dendrite | ≤ 20% of SOM synapses on the wrong branch (S_learn 0.87) | 30% (4/5 gated, S_learn 0.57) | the open branch gets the other SOM's inhibition, ρ_free falls |
| VIP → SOM | < 11% of a SOM cell's VIP input from the wrong channel | 11% (3/5, S_learn 0.66); uniform S ≈ 0 | the *other* context's SOM falls 31 → 10 Hz, both branches open |
| MD → VIP | none | MD_k reaching 25% of the other channel's VIP (1/5, S_learn 0.23) | same as VIP → SOM |

**Follow-up: VIP→SOM is calibrated far stronger than needed.**
- Own-channel SOM sits at 0 Hz with a large margin, so a little cross-talk also silences
  the other channel.
- Prediction (written after the first run): a weaker VIP→SOM keeps gating and widens the
  tolerance.

| VIP→SOM weight (× 3 nS) | cross 0 | cross 0.075 (11%) | cross 0.15 (20%) | MD→VIP spill 25% |
|---|---|---|---|---|
| ×1 (canonical) | pass, S_learn 0.92 | 3/5, 0.66 | 0/5, 0.05 | 1/5, 0.23 |
| ×0.5 | pass, 0.93 | 3/5, 0.81 | 1/5, 0.16 | 3/5, 0.48 |
| ×0.25 | pass, 0.93 | **pass, 0.90** | 2/5, 0.66 | 4/5, 0.81 |
| ×0.1 | pass, 0.93 (own SOM 3.5 Hz) | **pass, 0.92** | **pass, 0.87** | 3/5, 0.58 |

- **Conclusion:** the fragility to VIP→SOM cross-talk is mostly calibration.
  - At ×0.1, 20% wrong-channel input is tolerated.
  - The fully specific model still gates there, S_learn 0.93.
  - MD→VIP spill-over stays the weak point: it is never fully tolerated, best 4/5 at ×0.25.
- **Claim we can make:** gating needs the MD→VIP projection to respect the channel. The
  VIP→SOM and SOM→dendrite stages may be partly mixed.
- **Decision (2026-11-10):** the canonical VIP→SOM weight is now **×0.25**
  (`VIP2SOM_SCALE_CANON` in `model/context_circuit.py`, applied with the noisy SOM baseline;
  `vip2som_scale=1.0` reproduces the ×1 results, which are kept as `*_canonical_vip1*`).
  - At ×0.25 and MD 25 Hz the own SOM channel is silenced to 0.3 Hz, but at MD 20 Hz only to
    3.2 Hz.
  - So R5's S4 MD check now uses MD 0/25/40 Hz instead of 0/20/40.
  - R3 and the A/B experiments were re-run at ×0.25.

### Step 2 — Zhang 2025's SOM→VIP and PV→PV added (2026-11-10)
`experiments/zhang_wiring_test.py`, `results/current/zhang_wiring_test{,_summary}.json`,
`figures/zhang_wiring_test.png`.
- New model options `som2vip_nS`, `som2vip_wiring` and `pv2pv_nS`, all off by default.
  The canonical model is unchanged: R5 fast tier 11/11 with identical numbers.
- Zhang gives signs only, so weight and wiring are swept. p = 0.5; 5 seeds.
- Scale: mean SOM→VIP conductance ≈ 12 nS × w, against MD→VIP ≈ 0.4 nS at 25 Hz.

| SOM→VIP wiring | MD 25 Hz: works up to | fails at | MD 50 Hz |
|---|---|---|---|
| uniform (all SOM → all VIP) | 0.1 nS (VIP 5 Hz, own SOM 8 Hz, S_learn 0.91) | 0.2 nS: VIP 0 Hz, SOM 29 Hz, 0/5 gated | works to 0.2 nS (S_learn 0.94), fails at 0.5 (2/5) |
| cross (SOM_k → VIP_j) | 0.1 nS | 0.2 nS (2/5, S_learn 0.77) | — |
| own (SOM_k → VIP_k) | **≥ 0.5 nS** (all pass) | — | — |

- **Mechanism.** SOM→VIP makes a "SOM on / VIP off" state that MD must overcome.
  - With uniform or cross wiring, the active VIP channel is braked by the *other* context's SOM (30 Hz).
  - With own-channel wiring the switch is self-reinforcing: once VIP_k wins, SOM_k is silent.
- **PV→PV** at 0.05–1 nS lowers PV from 51 to 10 Hz. Gating, S (0.96), S_learn (0.91) and
  retention do not change.
- **Prediction vs result.**
  - Failure point predicted at 0.03–0.1 nS; measured at 0.1–0.2 nS.
  - 'own' less sensitive: yes, far less.
  - MD 50 Hz shifts the failure point about ×2: yes.
  - PV→PV inert for gating: yes.
- **Claim we can make:** Zhang's SOM→VIP is compatible with MD-gated learning when it is
  weak (≲ 0.1 nS, about a quarter of the MD drive), within-channel, or opposed by stronger MD.
  Strong cross-channel SOM→VIP abolishes MD disinhibition.

### Step 3a — recurrent network with Zhang's E→all recurrence (2026-11-11)
`model/network_circuit.py`, `experiments/network_test.py`,
`results/current/network_test{,_summary}.json`, `figures/network_test.png`.
- **Network:**
  - 20 canonical cells (soma plus 2 branches, VIP→SOM ×0.25) sharing the canonical
    interneurons;
  - MD is still a Poisson context signal.
- **Recurrence added:** E→E, E→SOM, E→VIP and E→PV.
  - AMPA, p = 0.2, delay 1 ms.
  - Not specific to a channel, because Zhang gives no branch structure.
  - Reference weights (gain 1): E→E 2.0, E→SOM 0.75, E→VIP 1.2, E→PV 0.9 nS. These are
    our own guesses, so a gain of 1 has no biological meaning.
- **Protocol:**
  - learn A for 8 × 3 s at 50 Hz, then B for 8 × 3 s;
  - read out with plasticity frozen at 10 Hz;
  - 5 seeds.
  - Pass: ≥ 90% of cells gated and S_learn > 0.5.
- **At gain 0 it matches the single cell:** ρ_free 0.926, ρ_inh 0.333, E 10 Hz,
  S_learn 0.93, S before learning 0.01.

| recurrence | passes up to | breaks at | how it breaks |
|---|---|---|---|
| all four pathways | gain 0.6 (E 13 Hz, S_learn 0.84) | 0.7: 80% gated, E 36 Hz; 1.0: 20%, E 111 Hz | the other VIP channel ignites (0.6 → 31 Hz), the other SOM channel falls, both branches open |
| E→E only | 0.6 (E 50 Hz, 93% gated) | 0.7: 77% gated, E 105 Hz; 1.0: E 284 Hz | runaway firing; bAP calcium potentiates the inhibited branch although its SOM stays at 31 Hz |
| E→VIP only | 0.7 (S_learn 0.84 ± 0.18) | 0.8: 40% gated; 0.9: none gated | the other VIP channel ignites (0.2 → 8 → 52 Hz), the other SOM channel falls to 4–8 Hz |
| E→SOM only | ≥ 1.0 | — | raises only the other channel's SOM (31 → 44 Hz); learning unchanged |
| E→PV only | ≥ 1.0 | — | lowers E to 7 Hz; harmless |

- **The failure is a cliff, not a slope.** As long as the network stays in its low-rate
  state, gating and learning are as in the single cell. They are lost when activity runs
  away, through one of two routes:
  - E→VIP: recurrence ignites the other context's VIP and disinhibits the wrong branch;
  - E→E: high firing makes the bAPs strong enough to potentiate the inhibited branch.
- **Prediction vs result.**
  - The failing pathways (E→VIP and E→E) and E→PV being harmless: correct.
  - The threshold: predicted at gain ≈ 0.1–0.2, measured at ≈ 0.6–0.7.
  - E→SOM slowing LTP: wrong, it does not.
- **Claim we can make:** MD-gated, branch-specific learning survives recurrent excitation
  that is not specific to a channel, provided the network stays stable at low rates. The
  limit is network stability, mainly whether E→VIP can ignite the inactive channel's VIP;
  the single-cell mechanism is not the limit.
- Step 3b (below) adds the PFC↔MD loop.

### Step 3b — MD from a PFC↔MD loop (2026-11-11)
`model/md_loop.py`, `network_circuit.py` option `md_loop=`, `experiments/network_loop_test.py`,
`results/current/network_loop_test{,_summary}.json`, `figures/network_loop_test.png`.
- **The loop:**
  - Context-coding PFC populations C_A and C_B; each excites its own MD channel and receives
    excitation back from it.
  - Shared inhibition, w_inh, makes the two contexts compete.
  - A context cue drives C_k.
  - Optional nonspecific feedback from the 20 plastic E cells' rate to **both** MD channels
    (w_em).
  - Optional loop cross-talk: a fraction x of the loop drive reaches the other channel.
- **Rate units, as in Zhang's RNN.**
  - A spiking LIF version had no regime between silence and 100–400 Hz latching, so it
    was dropped.
  - MD spikes are Poisson at the loop's rate and feed VIP/PV through the canonical synapses.
  - The parameters are ours, set so that ON MD ≈ 25 Hz and OFF ≈ 0 Hz.
- **Regimes:**
  - `amp`: loop gain 0.4, cue held for the whole epoch.
  - `persist`: gain 2 with saturation; a 0.5-s cue per epoch, after which the loop sustains MD.
  - `persist_weakcomp`: gain 3, too strong for the competition.
- **Protocol:** recurrence gain 0.35 (step 3a's safe range), step 3a protocol, 5 seeds.

| condition | MD own / other, context A | MD own / other, context B | gated | S_learn | result |
|---|---|---|---|---|---|
| Poisson MD (reference) | 25 / 0 | 25 / 0 | 100% | 0.94 | pass |
| `amp` | 25 / 0 | 25 / 0 | 100% | 0.93 | pass |
| `persist` | 25 / 0 | 25 / 0.1 | 100% | 0.92 | pass |
| `persist_weakcomp` | 25 / 0 | **25 / 25** | 100% after A | **−0.03** | fail: A's loop stays on during B, so B potentiates on both branches (ρ_B 0.925 / 0.925); A's memory kept (ret 1.000) |
| `amp` + E→MD, w_em 0.25 / 0.5 / 1 | 28–34 / 2.3–6.1 | same | 100% | 0.92 / 0.91 / 0.90 | pass at every weight |
| `persist` + E→MD, w_em 0.25 | 25 / 2.6 | 25 / 2.8 | 100% | 0.92 | pass |
| `persist` + E→MD, w_em 0.5 | 25 / 4.8 | 25 / **12.9** | 100% | 0.73 ± 0.22 | 2/5 seeds: A's loop re-ignites during B (25 / 25), S_learn 0.46 |
| `persist` + E→MD, w_em 1 | **25 / 23** | 25 / 25 | **0%** | −0.12 | fail: both loops on from the start; other SOM 3.8 Hz; E 27 Hz |
| `amp`, cross-talk 0.05 / 0.1 / 0.25 | 23 / 1.2, 21 / 2.3, 16 / 5.5 | same | 100 / 100 / 87% | 0.94 / 0.93 / 0.74 | pass, pass, fail (seed-dependent: 3/5 fully gated) |
| `persist`, cross-talk 0.05 | 25 / 1.6 | 25 / 1.7 | 100% | 0.93 | pass |
| `persist`, cross-talk 0.1 / 0.25 | **7.2 / 1.1**, 4.9 / 2.6 | same | 17% / 1% | 0.59 / 0.25 | fail: the sustained state collapses after the 0.5-s cue, so MD is on only during the cue |

- **Findings:**
  - A loop that **amplifies a held cue** is robust. It tolerates 10% loop cross-talk, and
    nonspecific E→MD feedback up to the largest weight tested (OFF MD 6 Hz). The feedback
    raises ON MD to 34 Hz, so PV lowers E from 11 to 6 Hz.
  - A loop that **sustains context by itself** brings three new requirements:
    - competition strong enough for its gain (otherwise the old context never switches off
      and the new pattern is learned on both branches);
    - loop specificity ≤ 5% (at 10% the sustained state collapses);
    - weak nonspecific E→MD feedback (≤ 0.25; at 0.5 the old loop re-ignites in 2/5
      seeds, at 1 both loops are on).
  - Neither regime touches the stored memory: ret_A is 1.000 everywhere. Every failure is
    a failure to *write* B on the right branch, or to gate at all.
- **Prediction vs result.**
  - `amp` and `persist` reproduce Poisson MD: correct.
  - Weak competition gives both channels on and B learned on both branches: correct.
  - `amp` with E→MD failing from w_em ≈ 0.5: **wrong**, it passes at 1.0. Step 1's
    spill-over test *moved* MD→VIP drive away from the ON channel. Here the ON channel gains
    drive as well, so own VIP stays strong. And with VIP→SOM ×0.25, an OFF MD of 6 Hz
    leaves the other SOM at 32 Hz.
  - `persist` with E→MD failing from w_em ≈ 1: correct; it is partial at 0.5.
  - Loop cross-talk degrades `amp` gradually and collapses `persist` at 10%: correct.
- **Claim we can make:** MD-gated, branch-specific learning works with an MD signal
  generated by a PFC↔MD loop. If the context must be held by the loop itself, rather than
  by a sustained cue, the loop needs its own specificity and competition. PFC feedback to
  MD that does not code the context must stay weak.

### Step 4a — alternation on the network (2026-11-12)
`experiments/network_alternation.py`, `results/current/network_alternation{,_summary}.json`,
`figures/network_alternation.png`.
- The canonical alternation protocol (32 × 3-s epochs, blocks of L, overlap f) on the step-3
  network at recurrence gain 0.35, with MD from the `amp` loop and with fixed Poisson MD.
  Learning at 50 Hz (as steps 3a/3b), recall with the 10 Hz frozen readout, S averaged over
  the 20 cells. 5 seeds; 115 runs.
- Prediction: the single-cell table is reproduced within ~0.1 for f ≤ 0.25 and keeps its shape
  at higher f; amp = Poisson.

| f | L = 1: network (amp) | single cell | L = 4: network (amp) | single cell |
|---|---|---|---|---|
| 0 | 0.93 / 0.92 | 0.94 / 0.95 | 0.93 / 0.92 | 0.94 / 0.95 |
| 0.25 | 0.67 / 0.50 | 0.63 / 0.50 | 0.92 / 0.92 | 0.91 / 0.90 |
| 0.5 | 0.32 / 0.12 | 0.28 / 0.12 | 0.85 / 0.08 | 0.82 / 0.11 |
| 0.75 | 0.18 / 0.03 | 0.06 / −0.01 | **0.68 / −0.15** | 0.46 / −0.14 |
| 1.0 | 0.07 / −0.07 | 0.02 / −0.05 | **0.41 / −0.41** | 0.10 / −0.16 |

- Fixed Poisson MD gives the same numbers within 0.01. No gating during learning (L = 4):
  S 0.01–0.03 at f = 0, 0.5, 1. E 12–17 Hz with gating, 68 Hz without.
- **Prediction holds for f ≤ 0.5.**
- ~~New: at high overlap with 12-s blocks the network is more recency-biased than the single
  cell.~~ **Corrected 2026-11-19 (step 4b below):** there is no network effect. At f = 0.75 the
  gap came from comparing the 10-seed single-cell mean with 5 network seeds (on the same seeds
  both give 0.68 / −0.15). At f = 1 it is the learning rate: a single cell learning at 50 Hz
  gives 0.41 / −0.45, the network 0.41 / −0.41.
- **Claim unchanged:** both contexts are recalled only for f ≤ 0.25 with 12-s blocks; the loop
  and the recurrence do not change that.

### Step 4b — what caused the network's extra recency? (2026-11-19)
`experiments/recency_cause.py`, `results/current/recency_cause{,_summary}.json`, `figures/recency_cause.png`.
- 2 × 2 design on the same 5 seeds (42–46), L = 4: single cell vs network × learning at 50 vs
  80 Hz, plus the network at recurrence gain 0. 60 new runs.
- Prediction: recurrence minor; no confident prediction for the rate effect.

| f | cell 80 Hz | cell 50 Hz | network 50 Hz (4a) | network gain 0 | network 80 Hz |
|---|---|---|---|---|---|
| 0.25 | 0.89 / 0.86 | 0.86 / 0.84 | 0.92 / 0.92 | 0.91 / 0.72 | — |
| 0.5 | 0.91 / 0.02 | 0.89 / 0.04 | 0.85 / 0.08 | 0.80 / 0.06 | 0.86 / **0.53 ± 0.13** |
| 0.75 | 0.68 / −0.15 | 0.71 / −0.13 | 0.68 / −0.15 | 0.58 / −0.14 | 0.64 / −0.14 |
| 1.0 | 0.11 / −0.18 | **0.41 / −0.45** | **0.41 / −0.41** | 0.30 / −0.30 | 0.33 / −0.32 |

- **f = 0.75:** no difference on matched seeds. The step-4a gap came from the 10-seed single-cell
  mean (seeds 47–51 are low; single-cell S ranges 0.84 to −0.23 across seeds). The network
  averages 20 cells, so its sd is ~4× smaller.
- **f = 1:** the learning rate explains it (cell at 50 Hz = network at 50 Hz). Recurrence adds a
  little (0.30 → 0.41).
- **New, unexplained:** the network learning at 80 Hz keeps the previous context at f = 0.5
  (0.53 ± 0.13, all seeds); the single cell at 80 Hz (0.02) and the network at 50 Hz (0.08) do
  not. Not a claim until understood.
- **Conclusion:** the network adds no recency of its own.

### Step 5 — robustness of the alternation claim and the remaining R3 gaps (2026-11-19)
`experiments/robustness_claims.py` (`results/current/robustness_claims{,_summary}.json`,
`figures/robustness_claims.png`); `experiments/robustness_r3.py canonical` extended.
- **R3 gaps closed:** bAP calcium (×0.2) and VIP→SOM (×0.25) scaled ×0.5–×1.5. Nothing changes
  (gating 5/5, S 0.93–0.94, S_learn 0.89–0.91). R3 has no knife-edge at ±25% over 16 parameters.
- **The claim** (L = 4: previous context kept at f = 0.25, S > 0.5; lost at f = 0.5) under ×0.75
  and ×1.25 of each of the 16 parameters, 5 seeds, 330 runs. Prediction: holds everywhere.
- **Result: holds in 30 of 32 conditions.** Baseline 0.89 / 0.86 at f = 0.25, 0.91 / 0.02 at 0.5.

| breaks at | f = 0.25 current / previous | f = 0.5 current / previous |
|---|---|---|
| gNMDA ×1.25 | 0.53 / 0.42 | 0.09 / 0.09 |
| SOM Poisson weight ×0.75 | 0.74 / 0.39 | −0.10 / 0.10 |

- Neither failure moves the overlap boundary: learning itself degrades (even the current
  context is barely recalled at f = 0.5). Both make the inhibited branch easier to potentiate
  (stronger NMDA, or SOM below ~30 Hz) — the same two directions where R3's S_learn drops
  (0.73, 0.81). SOM Poisson rate ×0.75 is borderline (previous 0.53 ± 0.34; current at f = 0.5 0.09).
- **Claim we can make:** the alternation result holds across ±25% of most parameters, provided
  SOM inhibition of the closed branch is strong relative to the NMDA drive.

### Step 6 — outdated figures re-made on the canonical model (2026-11-19)
- `robustness_r4_readout.py canonical` (`figures/robustness_r4_readout_canonical.png`, 7 seeds,
  learned on the canonical model): S after learning 0.90 / 0.91 / 0.62 / 0.31 / 0.05 / −0.13 at
  5 / 10 / 15 / 20 / 30 / 50 Hz; before learning ≈ 0 wherever the pattern evokes a response (at
  5–10 Hz it evokes < 0.3 Hz, so S is undefined; open symbols). Same window as the committed figure.
- `specificity_test.py canonical` (`figures/specificity_test_canonical.png`, VIP→SOM ×0.25):
  VIP→SOM tolerates 7.5% cross-talk (fails at 15%: 2/5, S_learn 0.66); SOM→dendrite 20%
  (fails at 30%); MD→VIP spill-over 25% (q 0.625) 4/5 gated, S_learn 0.81 — still the weak point.
  Matches the follow-up table above.

### Step 7 — every reproducible Yang 2016 figure (2026-11-19)
`experiments/yang_figures.py`, `plotting/yang_rate_model.py`, `notebooks/yang_replication.ipynb`,
`docs/reports/Yang2016_replication.pdf`, `figures/yang_replication/`. Summary in
`docs/reports/PAPER_COMPARISON.md`. New: Fig. 3 on a spiking neuron with 10–30 dendrites, Figs.
4–6 and Supp. 2, 4, 5, 6 with Yang's rate model refit to our neuron, Fig. 7c–e with tuning curves.

### Step 8 — does the inhibited branch weaken? (Yang Fig. 7c, 2026-12-07)
`experiments/inhibited_weakening.py`, `results/current/inhibited_weakening{,_summary,_epoch}.json`,
`figures/inhibited_weakening.png`.
- **Longer learning (40 runs):** A then B for 24 / 60 / 150 / 300 s per context, 50 and 80 Hz, 5 seeds.
  Prediction (from Fig. 7b: Δw −0.46 at 50 Hz over 300 s with SOM at 31 Hz) was w_inh ≈ 0.55 at 300 s.
  **Wrong:** w_inh = 1.00 at every length and rate; ρ_free 0.93, retention 1.000, S 0.93.
- **Cause, tested (15 runs):** the same 300 s per context at 50 Hz with the plasticity update applied
  every 3 s / 30 s / once (300 s): w_inh (A / B) **1.00 / 1.00, 0.96 / 0.99, 0.48 / 0.60**;
  ρ_free 0.93 / 0.92 / 0.90; retention with silent inputs 1.000 throughout; S 0.93 / 0.93 / 0.96.
- **Conclusion:** Yang Fig. 7c is reproduced when Eqs. 32–35 are applied over the protocol, as Yang
  does (Fig. 7b, 300 s). Applied every 3 s they let each synapse re-consolidate and erase slow
  depression (the same effect found for bAP drift, above). Fast potentiation, gating and silent-input
  retention do not depend on the update step.
- **Consequence:** our learning runs (3-s updates) miss slow depression. Results that rest on
  potentiation within seconds (gating, S, alternation with 3–12-s blocks, where true depression is
  ≲ 0.02 per block) are unaffected; anything relying on long exposure under inhibition is not
  reliable with 3-s updates. A proper fix integrates the synaptic efficacy continuously (or carries its
  state across epochs) instead of re-applying the closed form.

### Step 8b — continuous efficacy dynamics (the fix, 2026-12-07)
`src/v2/plasticity.py: ContinuousYangUpdate`, option `plasticity_update='continuous'` in
`context_circuit.run_context_protocol` and `network_circuit`, `tests/test_continuous_plasticity.py`.
- **Method:** Eqs. 32–35 come from an OU process for ρ. Its mean and variance compose exactly
  across epochs (mean ρ̄ + (m − ρ̄)E, variance W·E² + σ²(1 − E²), E = exp(−(Γp + Γd)/τ)), so the state
  (m from ρ = 0, m from ρ = 1, W) is carried across epochs instead of re-starting. The bistable commit
  (consolidation to the provisional value) happens when the synapse's presynaptic input goes silent.
  Unit tests: one epoch = the closed form; n constant epochs = one long epoch; silent synapses
  unchanged; a synapse with calcium gaps stays pending until its input stops.
  (A first commit rule, "commit when calcium stops crossing threshold", left w_inh at 0.90 and was
  dropped; those outputs are kept as `*_v1commit.json`.)
- **Longer learning, continuous (40 runs):** w_inh at 24 / 60 / 150 / 300 s per context =
  1.00 / 0.96 / 0.88 / **0.81** (50 Hz) and 0.96 / 0.87 / 0.79 / **0.74** (80 Hz); ρ_free 0.92,
  retention 1.000, S 0.93–0.95. The inhibited branch now weakens with time and with rate (Fig. 7c).
- **Why weaker than one 300-s update (0.48)? Weight feedback, tested (4 runs, 50 Hz, 300 s):** the
  same continuous run with the NMDA conductance frozen at its start value gives w_inh 0.39 / 0.53
  (mean 0.46 ≈ 0.48); αd per 3 s stays at 0.13 / 0.07. With the conductance free, αd falls from
  0.13 → 0.010 and 0.066 → 0.012 as w drops, ending at 0.77 / 0.81. So the remaining gap is the
  synapse's falling weight cutting its own NMDA calcium. A single 300-s update cannot see this
  (it holds w = 1 for the whole protocol), so 0.81 is the self-consistent value and 0.48 overestimates
  depression. `results/current/feedback_diag.json`.
- **A/B alternation, continuous vs per-epoch update (180 + 180 runs, 10 seeds, blocks L = 1 / 4 / 8
  epochs of 3 s, 32 epochs):** `results/current/alternation_experiment_canonical{,_continuous}*`,
  `figures/alternation_experiment_canonical{,_continuous}.png`. Recall S at the end (current /
  previous-context pattern):

  | f | L | per-epoch update | continuous |
  |---|---|---|---|
  | 0 | 1–8 | 0.94 / 0.95 | 0.94–0.95 / 0.95–0.96 |
  | 0.25 | 1 | 0.63 / 0.50 | **0.88 / 0.79** |
  | 0.25 | 4, 8 | 0.91 / 0.90 | 0.90–0.91 / 0.94–0.95 |
  | 0.5 | 4 | 0.82 / **0.11** | 0.92 / **0.83** |
  | 0.5 | 8 | 0.92 / **0.10** | 0.92 / **0.79** |
  | 0.75 | 4, 8 | 0.46–0.61 / −0.14 to −0.21 | 0.65 / −0.30 to −0.33 |
  | 1.0 | 8 | 0.36 / −0.38 | 0.57 / −0.55 |
  | no gating | 4 | ≈ 0 | ≈ 0 (identical) |

  Retention of A across a B block (f = 0.5, L = 4 / 8): 0.76 / 0.78 → 0.93 / 0.95.
  **Mechanism:** shared afferents (active in both contexts) are inhibited on each branch half the
  time. With the per-epoch update they re-potentiate in every disinhibited block (0.45 ↔ 0.88 swings),
  so the newest context takes over the shared inputs (recency). With the continuous update they
  drift down on both branches (0.2–0.4 at f = 0.5) and each context is carried by its own afferents,
  so both are kept. At f ≥ 0.75 there are too few unique afferents and recency gets stronger.
  **Caveat:** shared afferents are never silent, so under the "commit when input stops" rule they
  never consolidate during the run; their value is the provisional value of one 96-s protocol. The
  f ≥ 0.25 results depend on that rule.
- **Commit-rule check (180 runs, 2026-12-08, `plasticity_update='continuous_switch'`: every pending
  synapse also commits at each context switch; `*_canonical_contswitch*`):** with blocks of 4 or 8
  the results match the commit-on-silence rule. S (current / previous) at f = 0.5 is 0.93 / 0.73 (L = 4)
  and 0.92 / 0.78 (L = 8), against 0.92 / 0.83 and 0.92 / 0.79; shared afferents fall to 0.2–0.3 on
  both branches; retention 0.90 / 0.96. f = 0.25, 0.75 and 1.0 agree within 0.05. With L = 1 every
  epoch is a switch, so this rule is the old per-epoch update and gives its numbers exactly (f = 0.25:
  0.63 / 0.50; f = 0.5: 0.28 / 0.12). **Conclusion:** with blocks of several epochs, keeping the
  previous context at f = 0.5 does not depend on the commit rule. The gain at L = 1 does, so it is not
  claimed.
- **Decision (2026-12-08):** `plasticity_update='continuous'` (commit on silence) is the default in
  `context_circuit` and `network_circuit`. The per-epoch-update outputs of the experiments re-run on it
  are in `results/pre_continuous/` and `figures/pre_continuous/`. `alternation_experiment_canonical*`
  is now the continuous run. `epoch_length_check.py` pins `'epoch'` (it studies that update).
  Re-run on the new default: specificity_test, robustness_r3, robustness_r4_readout,
  overlap_experiment (canonical), network_alternation, robustness_claims, recency_cause.
  Other results in `results/current/` from before 2026-12-08 used `'epoch'`.

### Step 9 — steps 4–6 re-run on the continuous update (2026-12-08)
Same scripts, seeds and arguments as before; old outputs in `results/pre_continuous/`. Changes found
by diffing every number in the old and new summaries (threshold 0.05).
- **Unchanged:** specificity (3 of 221 numbers moved; same tolerances: VIP→SOM 7.5%, SOM→dendrite
  20%, MD→VIP q 0.625 4/5). R4 readout S after learning 0.90 / 0.91 / 0.64 / 0.32 / 0.06 / −0.12
  (within 0.02). R3 pass counts identical (gating 59/65, S 61/65, retention 65/65, S_learn 59/65;
  no knife-edge at ±25%). In R3 the inhibited branch ends lower (ratio free/inh 2.78 → 2.92), and
  retention when the input is never silenced falls (0.50 → 0.35). Both are the slow depression the
  per-epoch update erased. S_learn at gNMDA ×1.25 / ×1.5 rises 0.73 / 0.64 → 0.88 / 0.86.
- **Changed: A/B alternation at f = 0.5 (L = 4).** S current / previous:

| f | cell 80 Hz | cell 50 Hz | network 50 Hz | network gain 0 | network 80 Hz |
|---|---|---|---|---|---|
| 0.25 | 0.88 / 0.96 | 0.89 / 0.93 | 0.92 / 0.93 | 0.92 / 0.92 | — |
| 0.5 | 0.92 / **0.70 ± 0.31** | 0.89 / **0.48 ± 0.38** | 0.93 / **0.82 ± 0.11** | 0.90 / 0.45 ± 0.20 | 0.89 / **0.90 ± 0.03** |
| 0.75 | 0.92 / −0.36 | 0.89 / −0.27 | 0.89 / −0.34 | 0.84 / −0.31 | 0.80 / −0.35 |
| 1.0 | 0.50 / −0.51 | 0.92 / −0.89 | 0.76 / −0.79 | 0.60 / −0.62 | 0.60 / −0.61 |

  (Old values at f = 0.5: previous 0.02 / 0.04 / 0.08 / 0.06 / 0.53.)
- **Step 5's claim no longer holds as stated.** "Previous context lost at f = 0.5" fails at the
  baseline and at 20 of the 32 ±25% conditions. Over all 165 f = 0.5 runs (33 settings × 5 seeds),
  previous S ≥ 0.7 in 47% (old 4%) and < 0.2 in 27% (old 73%). Single cells split by seed: baseline
  0.33 / 1.0 / 0.31 / 1.0 / 0.85. The network averages 20 cells and keeps the previous context
  reliably (0.82 ± 0.11 at 50 Hz, 0.90 at 80 Hz). f = 0.25: both contexts kept everywhere.
- **Step 4b revised:** the "unexplained" network-at-80-Hz result (0.53) was the first sign of this.
  It is now the general picture, not an exception. The network still adds no recency of its own;
  recurrence (gain 0 → 1) raises previous-context recall at f = 0.5 (0.45 → 0.82).
- **Recency at f ≥ 0.75 is stronger** in the cell, the network and the single-switch overlap
  experiment (f = 1: S_A after B −0.28 → −0.65; current context recalled better, 0.36 → 0.68).
- **New claim:** with MD gating and blocks of several epochs, both contexts are kept while each
  has at least half of its afferents to itself (f ≤ 0.5). In single cells f = 0.5 is the edge (seed-dependent);
  in the network it holds. When most afferents are shared (f ≥ 0.75), the newest context wins.
- **Second round (2026-12-08): every remaining per-epoch result re-run** (old outputs in
  `results/pre_continuous/`, `figures/pre_continuous/`):
  - R2 (`robustness_r2.py canonical`): gated 20/20; ρ free 0.917–0.918, inhibited 0.281–0.333 (was
    0.927–0.928 / 0.331–0.333); dt check passes (max Δρ 0.003, was 0.0001); soma unchanged.
  - Retention, A's inputs active during B (`retention_md_context.py canonical`): with A's branch
    inhibited, 0.69 ± 0.26 → **0.59 ± 0.30** (7 of 10 seeds partly erased, was 6). Still bimodal; not
    claimed. Silent inputs, or A's branch not inhibited: 1.000 as before.
  - PV arm (`retention_pv_arm.py 5 0.6 0.1 canonical`): retention with active inputs 0.60–0.77 (was
    0.76–0.87), about the same across MD→PV ×0–×3. MD→PV still changes gain, not what is stored.
    Context mode 1.000.
  - Network step 3a (`network_test.py`): unchanged below the stability limit (no gating or S_learn
    change > 0.05 at gains ≤ 0.6); at gain 1 (already failing) S_learn 0.33 → 0.21.
  - Network step 3b (`network_loop_test.py`): unchanged except the amp loop at 25% cross-talk, which now
    gates in 100% of cells (was 87%).
  - Yang Fig. 7 (`yang_figures.py`, 20 jobs): S before / after 0.05 / 0.94 (was 0.06 / 0.92); w of A
    on its own / other branch 2.75 / 1.00 (was 2.78 / 1.00). Notebook re-executed, figures and
    `Yang2016_replication.pdf` regenerated.
  - Not re-run, as they don't use the plasticity default: the ketamine sweep (legacy `full_circuit`),
    plasticity-free calibrations, and `epoch_length_check` (pinned to `'epoch'`).

### Step 10 — why do single cells split by seed at 50% overlap? (2026-12-08)
`experiments/split_cause.py`, `results/current/split_cause{,_test}.json`, `figures/split_cause.png`.
- **Who splits:** at f = 0.5, L = 4, 8 of 10 seeds keep the previous context (S 0.85–1.0), seeds 43
  and 45 do not (0.31, 0.33). In those two the shared afferents on the current branch end at
  0.67 / 0.92 instead of ~0.11.
- **Diagnostic (10 runs, same seeds, exact reproduction):** per-synapse calcium drive and pending state
  per epoch. Prediction ("decided during inhibited blocks") **wrong**: every inhibited block brings
  the shared synapses to the same point, ρ ≈ 0.33 (w ≈ 1). The split happens when the branch
  re-opens. Open-block α_d is saturated (~3 s per 3 s), so they re-potentiate only if
  α_p > γd·3/γp ≈ 0.67 s. At w = 1, α_p was 2.8 s in the first block but 0.03–2.9 s at re-opening,
  lower where the open branch is more disinhibited (vs VIP: Spearman −0.74; vs residual SOM: +0.75;
  p < 0.001). α_p at re-opening predicts the shared synapses' end state (+0.83, p < 0.001). Escape builds
  up over several re-openings; the first alone misclassifies 7 of 20 branch × seed cases.
- **Test (60 runs, one 3-s epoch from set weights, 10 seeds):** shared synapses at w = 1, α_p at MD
  ×0.75 / ×1 / ×1.25: 1.46 / 2.83 / 2.88 with weak A-only synapses, **2.04 / 0.27 / 0.01** with strong
  ones; median branch V −9.7 / −5.6 / −5.5 mV with strong ones (−10.8 at ×1 with weak). Prediction
  holds.
- **Mechanism:** NMDA calcium of a weak synapse is non-monotonic in branch voltage. Once a branch's
  own synapses are strong and the branch is fully disinhibited, the plateau sits near E_NMDA (0 mV)
  and a weak shared synapse lacks the driving force to reach θ_p. It is depressed in each re-opened
  block, and weight feedback locks it low. The shared inputs leave both branches, and each context
  is carried by its own inputs. With less complete disinhibition (residual SOM on the open branch,
  set per seed by SOM/VIP noise) the plateau sits lower, the shared synapses re-potentiate, and the
  newest context takes them (recency). This also explains step 9's parameter sweep: MD rate,
  MD→VIP, VIP→SOM ×1.25 keep the previous context (0.94–0.96); MD rate and MD→VIP ×0.75 lose it.
- **Caveat:** Yang's Eq. 13 drives calcium with the NMDA current (reversal 0 mV). A calcium flux with
  its own reversal (~+120 mV, GHK) would not lose driving force at −5 mV. So the result depends on
  this simplification. **Checked in step 11: it does not survive** a calcium-specific driving force.

### Step 11 — does step 10 survive a calcium-specific driving force? (2026-12-08)
`experiments/ca_driving_check.py`, `results/current/ca_driving_check.json`, `figures/ca_driving_check.png`;
option `ca_drive=(rev_mV, ref_mV)` in `context_circuit.run_context_protocol` (default unchanged).
- **Method:** the calcium term's driving force (0 mV − V) becomes (E_Ca − V), E_Ca = +120 mV, scaled to
  equal the default at a reference voltage (Yang's thresholds were set for the default). Two references
  bracket the calibration: −10 mV (open plateau in the first learning epoch) and −40 mV. The identity
  setting (E = 0) reproduces the default exactly (α_p 2.8250 / 0.0967 in both).
- **Prediction (before running):** no collapse of a weak synapse's calcium on a depolarised branch; shared
  synapses re-potentiate; at f = 0.5 the previous context is lost. **Holds.**
- **Test** (strong own synapses, shared at w = 1, α_p at MD ×0.75 / ×1 / ×1.25): Yang 2.04 / 0.27 / 0.01 s;
  E_Ca, ref −10: 2.33 / 2.87 / 2.89; ref −40: 2.83 / 2.94 / 2.95.
- **Alternation** (12-s blocks, 50 Hz, 10 seeds), S current / previous (previous kept, S > 0.5):

| f | Yang (NMDA current) | E_Ca, ref −10 mV | E_Ca, ref −40 mV |
|---|---|---|---|
| 0 | 0.94 / 0.95 (10/10) | 0.94 / 0.95 (10/10) | 0.94 / 0.95 (10/10) |
| 0.25 | 0.90 / 0.95 (10/10) | 0.46 / 0.48 (6/10) | 0.88 / 0.45 (5/10) |
| 0.5 | 0.92 / 0.83 (8/10) | 0.23 / 0.13 (0/10) | 0.79 / 0.02 (0/10) |

- **Conclusion:** gating, learning and retention with disjoint inputs do not depend on the calcium model.
  Keeping both contexts when they share inputs does. With Yang's NMDA-current calcium, step 10's
  driving-force collapse keeps both up to f = 0.5; with a calcium-specific driving force, shared synapses
  re-potentiate on the open branch and are either taken by the newest context (ref −40: recency) or
  stay strong on both branches (ref −10: neither context well recalled). The previous context is half
  kept at f = 0.25 and lost at f = 0.5. The network results at f = 0.5 (step 9) rest on the same
  mechanism and are not claimed either. Not yet run with E_Ca: the network, the ±25% sweep, and Yang
  Fig. 7c weakening.

### Step 12 — GHK calcium flux, recalibrated to Yang Fig. 7b (2026-12-08)
`experiments/ghk_calcium.py`, `results/current/ghk_calcium.json`, `figures/ghk_calcium.png`; option
`ca_drive=('ghk', scale)` in `context_circuit` and `network_circuit` (default unchanged).
- **Model:** with internal calcium ≈ 0 the GHK flux through NMDA receptors is ∝ V/(exp(V/k) − 1),
  k = RT/2F = 13.36 mV. It tends to |V| at hyperpolarised V (Yang's driving force), is k at 0 mV and is
  small only well above 0 mV. One free parameter, the scale; thresholds and kappa unchanged.
- **Calibration (324 runs, selection rule fixed before running):** Yang Fig. 7b protocol at scale
  0.3–2.0. **Scale 1.0 (unscaled) fits:** disinhibited branch 0 / −0.36 / +0.63 / +1.48 at
  5 / 10 / 15 / 20 Hz (Yang's calcium: 0 / −0.26 / +0.17 / +1.05), default inhibition Δw(50 Hz) −0.47
  (target −0.46) and no LTP to 150 Hz, medium inhibition LTP from 150 Hz (same). 0.3–0.7 break a regime;
  1.4 and 2.0 over-depress (−0.72). Yang's thresholds carry over unchanged.
- **Validation (100 runs). Prediction (before running): previous context partly kept at f = 0.25, lost
  at f = 0.5; network follows the cell. Holds.**
  - Mechanism test: shared synapses at w = 1 with strong own synapses, MD ×1 / ×1.25: 2.93 / 2.94 s above
    θp (Yang's calcium 0.27 / 0.01). No step-10 collapse.
  - Single cell, S current / previous: f 0: 0.94 / 0.95 (10/10); f 0.25: 0.91 / **0.50 ± 0.19** (6/10);
    f 0.5: 0.85 / **0.01 ± 0.19** (0/10).
  - Network (amp MD loop): f 0.25: 0.91 / **0.45 ± 0.09**; f 0.5: 0.92 / **0.01 ± 0.03**.
- **Conclusion:** with a physical calcium flux that reproduces Yang Fig. 7b without changing his
  thresholds, MD gating separates contexts and protects them fully when their inputs are disjoint. Inputs
  shared by alternating contexts are re-learned by the newest context: about half of the previous context
  is kept at 25% overlap and none at 50%, in the single cell and in the network alike. Retention with
  shared inputs at 50% overlap (steps 9–10) came from Yang's NMDA-current calcium.
- **Decision (2026-12-08): the default stays Yang's NMDA-current calcium** (`ca_drive='nmda'`); GHK is
  an option (`ca_drive='ghk'`) and the sensitivity result above. A full re-run with GHK as default was
  started and stopped at this decision; its finished part is kept in `results/ghk_run/` and
  `figures/ghk_run/`. All regression tests passed with GHK (replication 11/11). Against Yang's calcium:
  R2 20/20 (same), R4 readout within 0.01, inhibited-branch weakening unchanged (no number moved > 0.05),
  specificity about the same (MD→VIP q 0.625: 3/5 gated, was 4/5). Alternation (10 seeds), previous
  context at f = 0.25: 0.50 / 0.53 at L = 4 / 8 (Yang 0.95 / 0.94); at f = 0.5: 0.01 / −0.00 (Yang
  0.83 / 0.79). Not run with GHK: single-switch overlap, network alternation (except step 12's 10 runs),
  recency_cause, robustness_claims, R3, retention, network 3a/3b, Yang Fig. 7.

### Step 13 — SOM at Yang's ~10 Hz, dendritic inhibition recalibrated (2026-12-09)
`experiments/som10.py`, `results/current/som10.json`, `figures/som10.png`. Model default unchanged.
- **Method:** SOM Poisson drive lowered until the MD-off SOM fires at 10 Hz (E* = 30.8 Hz × 2 nS, against
  60 Hz for the canonical 31 Hz); then gGABA (SOM → dendrite, per spike) chosen from 4–16 nS by a rule
  fixed before running (smallest value with 10/10 seeds gated and mean S, S_learn ≥ 0.85 on seeds 42–51).
  The analysis first re-applied the rule to all 20 seeds and printed g* = 10; fixed to use the calibration
  seeds only, so g* = 8 nS (the value the validation ran at).
- **Prediction (before running):** E* ≈ 30–35 Hz, g* ≈ 8–12 nS; gating, S, S_learn, Fig. 7b and
  alternation as in the canonical model. **Partly holds.**
- **Calibration:** 4 nS 7/10 gated (S_learn 0.65); 6 nS 10/10 (S 0.85, S_learn 0.85, at the edge);
  **8 nS 10/10 (S 0.88, S_learn 0.91)**; 10–16 nS 10/10 (S 0.90–0.91, S_learn 0.94–0.95).
- **Validation at 8 nS:** 20 seeds 19/20 gated (canonical 20/20; seed 57's inhibited branch potentiated,
  ρ 0.91), S 0.89, S_learn 0.88. Yang Fig. 7b: disinhibited 0 / −0.38 / +0.59 / +1.49 at 5 / 10 / 15 /
  20 Hz (canonical 0 / −0.26 / +0.17 / +1.05); default inhibition (SOM 10 Hz) no LTP to 150 Hz, Δw −0.52 /
  −0.58 / −0.55 at 30 / 40 / 60 Hz (Yang −0.46 at 50 Hz); SOM drive ×0.6 (4 Hz) LTP from 30–40 Hz, where
  the canonical ×0.6 (13 Hz) and Yang's medium inhibition give LTP only from ~150 Hz.
- **Alternation (12-s blocks, 50 Hz, 10 seeds), S current / previous:** f 0: 0.91 / 0.92 (10/10 kept);
  f 0.25: 0.67 / 0.71 (8/10; canonical 0.90 / 0.95); f 0.5: 0.11 / 0.08 (1/10; canonical 0.92 / 0.83).
- **Conclusion:** gating at Yang's SOM rate works if each SOM spike inhibits the dendrite twice as strongly
  (8 nS vs 4 nS), so the mean inhibitory conductance is ~2/3 of the canonical one. Single-context gating,
  learning and the default-inhibition Fig. 7b regime carry over. Alternation with shared inputs does not:
  at 50% overlap neither context is recalled, and at 25% recall drops to ~0.7. So the overlap result
  depends on the SOM regime as well as on the calcium model (steps 11–12). Not investigated why. Not
  made canonical.

### Step 14 — sparse readout: does it widen the learned-gating window? (2026-12-09)
`experiments/sparse_readout.py`, `results/current/sparse_readout.json`, `figures/sparse_readout.png`;
option `aff_active_frac` in `context_circuit` (default 1.0, unchanged).
- **Method:** learned weights from the R4 readout runs (7 seeds); at readout a fixed random fraction q of
  each pattern's 20 afferents fires (q = 1 / 0.5 / 0.25), per-synapse rate 5–80 Hz; 336 runs.
- **Prediction (before running):** S depends on total drive q × 20 × rate, so the per-synapse window
  widens ~1/q and the total-drive window does not move. **Wrong: sparse readout widens it more.**
- **Result, S after learning (before learning ≤ 0.43 everywhere):**

| per-synapse rate (Hz) | 5 | 10 | 15 | 20 | 30 | 40 | 60 | 80 |
|---|---|---|---|---|---|---|---|---|
| q = 1 (20 of 20) | 0.90 | 0.91 | 0.64 | 0.32 | 0.06 | −0.05 | −0.18 | −0.24 |
| q = 0.5 (10 of 20) | 0.32 | 0.88 | 0.91 | 0.93 | 0.94 | 0.92 | 0.89 | 0.84 |
| q = 0.25 (5 of 20) | 0.33 | 0.38 | 0.38 | 0.48 | 0.75 | 0.89 | 0.91 | 0.91 |

  In total drive the window (S ≥ 0.8) is 100–200 Hz at q = 1 and 100–800 Hz at q = 0.5. The soma
  fires less (max 10 Hz at q = 0.5, 80 Hz, against 29 Hz at q = 1). A likely reason, not tested: each
  synapse's NMDA conductance saturates with its own rate, so the same total drive from fewer synapses
  gives less conductance on the weakly weighted wrong branch.
- **Conclusion:** with half of a pattern's synapses active, as in Yang's subset activation, learned gating
  holds from 10 to 80 Hz per synapse (8-fold) instead of 5–10 Hz. The narrow window was a property of
  driving every synapse of a pattern at once.

### Step 15 — combined channel cross-talk, against the literature (2026-12-09)
`experiments/crosstalk_combined.py`, `results/current/crosstalk_combined.json`,
`figures/crosstalk_combined.png`; literature in `docs/reports/LIT_md_vip_wiring.md`.
- **Literature:** the cell-type chain MD → VIP(L1b) → SOM → dendrite is supported in mouse PFC; the
  channel-specific version is not. Local VIP → SOM connectivity is dense and close to random (62.5% for
  nearby pairs), i.e. ~50% cross-talk between two channels in one neighbourhood.
- **Method:** all three stages leak at once (`specificity_test.measure`, 10 seeds per level). VIP → SOM
  cross is the absolute connection probability to the other channel (own 0.6), so 'uniform' (0.6) is
  random wiring at about the measured density.
- **Prediction (before running):** 'low' gates in every seed, 'mid' marginal, 'high' and above fail
  (S_learn < 0.5). **Holds except 'low' (8/10).**

| level (MD→VIP q; VIP→SOM; SOM→dend) | share of a SOM cell's VIP input from the other channel | gated | S | S_learn | VIP on / off (Hz) | SOM own / other (Hz) | ρ free / inh |
|---|---|---|---|---|---|---|---|
| specific (0.5; 0; 0) | 0% | 10/10 | 0.91 | 0.94 | 33.1 / 0.0 | 0.4 / 30.9 | 0.92 / 0.32 |
| low (0.55; 0.0375; 0.05) | 6% | 8/10 | 0.91 | 0.79 | 23.8 / 2.7 | 1.3 / 15.7 | 0.92 / 0.40 |
| mid (0.625; 0.075; 0.1) | 11% | 5/10 | 0.64 | 0.59 | 13.7 / 3.7 | 4.5 / 14.2 | 0.92 / 0.56 |
| high (0.75; 0.15; 0.2) | 20% | 2/10 | 0.45 | 0.36 | 4.9 / 2.4 | 14.4 / 18.7 | 0.47 / 0.35 |
| very_high (0.875; 0.3; 0.3) | 33% | 0/10 | 0.16 | 0.02 | 1.6 / 1.1 | 23.8 / 24.3 | 0.30 / 0.30 |
| uniform (1.0; 0.6; 0.5) | 50% | 0/10 | 0.23 | 0.25 | 0.4 / 0.5 | 28.3 / 28.3 | 0.31 / 0.31 |

  (Retention is 1.000 at every level: A's synapses stay where they were after B; uninformative here.)
- **Conclusion (corrected 2026-12-09 after step 16's smoke test):** two failures are mixed here.
  - Low and mid: cross VIP input silences the closed channel's SOM (31 → 16 Hz at 6%), so the inhibited
    branch learns too (ρ_inh 0.40 → 0.56).
  - High and above: `md_vip_frac` keeps the total MD → VIP drive constant, so spreading it over more VIP
    cells pushes each below threshold (VIP 33 → 0.4 Hz). Both SOM channels stay at ~28 Hz, both
    branches stay closed and nothing learns (ρ_free 0.31). That is a property of how q is defined, not
    of cross-talk. First written up as "SOM no longer separates the channels", which is wrong for these
    levels.
  - Random VIP → SOM alone, with MD driving its own half of VIP, is measured cleanly in step 16 (MD → SOM
    off): 0/5 gated, both SOM channels at 2.4 Hz, both branches potentiate (ρ 0.92 / 0.92).
  - So at the wiring density the literature reports there is no gating, as stated, and the model needs
    channel specificity somewhere. Possible routes (literature): channels learned by plasticity (Yang's
    proposal), branches in different dendritic domains with SOM-subtype targeting, or control onto SOM
    directly (tested in step 16).

### Step 16 — MD control onto SOM, with random local wiring (2026-12-09)
`experiments/md2som_control.py`, `results/current/md2som_control.json`, `figures/md2som_control.png`;
option `md2som_cross` added to `context_circuit` (default 0 keeps the original draws).
- **Method:** Yang Fig. 5e,f scheme. VIP → SOM random (cross 0.6 = own); MD_k drives its own half of VIP,
  which has no channel meaning once VIP → SOM is random. MD_k also excites a fraction of the OTHER
  channel's SOM (`md2som_frac`, `md2som_nS`). Calibration: 2 fractions × 6 weights × SOM → dendrite cross
  0 / 0.2, 5 seeds (130 runs); rule fixed before running (smallest total MD → SOM drive with 5/5 gated, S and
  S_learn ≥ 0.85 at SOM → dendrite 0). Validation: 20 seeds, SOM → dendrite 0.2 (10 seeds), MD → SOM
  cross-talk 10–50% (10 seeds each), alternation (10 seeds). 221 runs.
- **Smoke test before running:** `md_vip_frac` 1.0 (first choice for "MD → VIP without channel preference")
  silences VIP (34 → 0.3 Hz; see step 15 correction), so it was dropped.
- **Prediction (before running):** settings that bring the closed SOM to ~30 Hz restore gating (5/5,
  S, S_learn ≥ 0.85), also at SOM → dendrite 0.2; MD → SOM tolerates ≥ 20% cross-talk; alternation as
  canonical at f ≤ 0.25. **Holds for gating at SOM → dendrite 0 only.**
- **Calibration (SOM → dendrite 0):** MD → SOM off 0/5 gated (S_learn 0.02). Gating comes back once the
  closed SOM is at ~30 Hz: 50% targeted at 1 nS (closed SOM 29 Hz) 5/5, S 0.94, S_learn 0.92; 100% at
  0.75 nS (32 Hz) 5/5, S_learn 0.89; stronger is no better. **Chosen: 50% at 1 nS.**
- **Validation at 50%, 1 nS:**
  - 20 seeds: 18/20 gated (canonical 20/20; R2 criterion ≥ 19/20 not met), S 0.90, S_learn 0.89.
  - SOM → dendrite cross 0.2: 7/10 gated, S_learn 0.73 (canonical tolerates 0.2). At 100% targeting and
    ≥ 1 nS the over-driven closed SOM (55–150 Hz) leaks onto the open branch and closes it (ρ_free 0.40).
  - MD → SOM cross-talk: 10% 8/10 (S_learn 0.71), 20% 6/10 (0.69), 30% 5/10 (0.49), 50% 3/10 (0.30).
  - Alternation, S current / previous: f 0 0.84 / 0.85 (9/10), f 0.25 0.76 / 0.82 (8/10), f 0.5 0.38 /
    0.08 (1/10). Canonical 0.94 / 0.95, 0.90 / 0.95, 0.92 / 0.83.
- **Conclusion:** control onto SOM does what Yang showed. It makes gating independent of the local VIP → SOM
  wiring: with random VIP → SOM, gating goes from 0/5 to 18/20. But it does not remove the need for channel
  specificity; it moves it. MD → SOM itself tolerates less than 10% cross-talk, about the same as VIP → SOM did,
  and the circuit is less robust overall (18/20, SOM → dendrite 0.2 7/10, lower recall). What it buys is
  where the specificity sits: in a long-range thalamic projection, where topographic channels are more
  plausible than in dense local wiring, but MD → SOM in PFC is reported as weak and was not verified
  (LIT_md_vip_wiring.md; Zhang 2025 has no MD → SOM). The previous context at f = 0.5 is lost here too, as
  with GHK calcium (step 12) and SOM at 10 Hz (step 13): keeping it is specific to the canonical setting.
  Not made canonical.

### Still to do
- Channel specificity: random local VIP → SOM wiring abolishes gating (step 15). MD → SOM control
  restores it but needs MD → SOM itself channel-specific to < 10% (step 16). Untested routes: channels
  learned by plasticity, SOM-subtype dendritic domains.
- Keeping the previous context at 50% overlap holds only in the canonical setting: it is lost with GHK
  calcium (step 12), SOM at 10 Hz (step 13) and MD → SOM control (step 16). Not claimed.
- The readout window is wide with a sparse readout (step 14); the default readout still drives all
  synapses of a pattern.
- Step 3b is done with rate-unit context populations. A spiking context/MD loop is not built (no regime found).
- Inhibited-branch weakening is slow at the 8 × 3-s learning length.
