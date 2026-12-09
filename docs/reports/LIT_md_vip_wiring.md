# Literature check: is the channel-specific MD → VIP → SOM → branch wiring defensible? (2026-12-08)

Compiled by an automated literature search (web search plus reading the papers). Full text was read
for Anastasiades 2021, Pfeffer 2013, Mukherjee 2021, Yang 2016, Canetta 2020 and Rikhye 2018; the
other papers were read at abstract level. Check each number against the paper before citing it.
Context: step 15 of `PLAN_robustness.md` and `experiments/crosstalk_combined.py`.

## 1. Does MD project to PFC VIP cells?

**Established**
- **MD → L1b VIP+ cells in mouse prelimbic cortex** (Anastasiades, Collins & Carter 2021, *Neuron*,
  doi:10.1016/j.neuron.2020.10.031).
  - Rabies tracing: MD supplies 36% of thalamic input to VIP+ cells, against 17% for NDNF+.
  - EPSCs are small and unbiased: about 41 pA at VIP+ against 57 pA at NDNF-type cells. VIP+ cells
    are recruited because they are more excitable (spike probability 0.81 vs 0.33).
  - VIP+ → L2/3 SOM+ is strong (342 pA); VIP+ → pyramidal and PV is weak (about 21–28 pA).
  - Whole-brain rabies studies (Ährlund-Richter 2019; Sun 2019; *Nat Neurosci*) found no major
    difference in thalamic input across PFC interneuron types.
- **MD → VIP is needed for MD's in-vivo amplification of PFC connectivity**: silencing VIP removes it
  (Mukherjee et al. 2021, *Nature*, doi:10.1038/s41586-021-04056-3).
- **MD also drives feedforward inhibition** through PV cells in dorsal ACC (Delevich et al. 2015,
  *J Neurosci*, doi:10.1523/JNEUROSCI.4565-14.2015) and through CCK+ cells in prelimbic L3
  (Kamalova et al. 2024, *J Neurosci*, doi:10.1523/JNEUROSCI.0957-23.2024).

**Contradicting:** in L2/3, MD favours PV over VIP; only 50% of VIP cells responded to the first MD
pulse (Canetta et al. 2020, *Cereb Cortex Commun*, doi:10.1093/texcom/tgaa084).

**Absent:** primate MD → VIP data; any 2022–2025 PFC paper on MD → VIP or MD → NDNF.

## 2. Channel or topographic specificity

**Suggestive**
- **Separate MD cell types target separate interneuron classes** (Mukherjee 2021): D2+ MD cells
  target VIP and GRIK4+ cells target PV, in separate domains of lateral MD. Measured by mGRASP, this
  is a preference, not exclusive.
- **Context-selective MD neurons exist** and pool context-matched PFC input (Rikhye et al. 2018,
  *Nat Neurosci*, doi:10.1038/s41593-018-0269-z). Recruitment of disinhibition is speculative.
- **Primate MD → frontal projections are topographic between areas** (Goldman-Rakic & Porrino 1985,
  *J Comp Neurol*, doi:10.1002/cne.902420406).
- **Compartment-specific SOM inhibition:**
  - CA1 interneurons select branch types (Bloss et al. 2016, *Neuron*; DOI not checked).
  - Martinotti subtypes divide by dendritic domain: tuft vs L2/3 dendrites (Nigro et al. 2018,
    *J Neurosci*, doi:10.1523/JNEUROSCI.2415-17.2017).
  - Silencing SST cells abolishes branch-specific Ca2+ spikes (Cichon & Gan 2015, *Nature*,
    doi:10.1038/nature14251).
  - SOM inhibition can act on single spines (Chiu et al. 2013, *Science*).

**Absent or against**
- Single rat MD neurons project to several prefrontal areas, with patchy arbors about 1 mm across
  (Kuramoto et al. 2017, *J Comp Neurol*, doi:10.1002/cne.24054).
- No study shows separate MD subpopulations feeding separate VIP pools within one area, or VIP → SOM
  → branch labelled lines.

## 3. How specific are VIP → SOM and SOM → dendrite?

**Established**
- **Dense local connectivity** (Pfeffer et al. 2013, *Nat Neurosci*, doi:10.1038/nn.3446, mouse V1):
  VIP → SST 62.5% for pairs 25–100 µm apart; SST → pyramidal 12/12 pairs.
- **Near-complete, promiscuous SOM → pyramidal connectivity in frontal cortex** (Fino & Yuste 2011,
  *Neuron*, doi:10.1016/j.neuron.2011.02.025).
- **VIP and SOM fire as co-active populations** (Karnani et al. 2016a, *Neuron*,
  doi:10.1016/j.neuron.2016.02.037).
- **Yang 2016's own parameters** (*Nat Commun*, doi:10.1038/ncomms12815):
  - P(SOM → pyramidal) ≈ 0.6, about 5 SOM cells per dendrite.
  - Random SOM → dendrite wiring still gives gating selectivity of about 0.5.
  - With control onto VIP only, they needed P(VIP → SOM) ≈ 0.1 and state the column-scale value is
    unknown.

**Suggestive:** a single VIP cell opens a hole in SOM inhibition only about 120 µm wide
(Karnani et al. 2016b, *J Neurosci*, doi:10.1523/JNEUROSCI.3646-15.2016).

## Bottom line
- **Supported:** the cell-type chain MD → VIP(L1b) → SOM → dendrite, in mouse PFC.
- **Not supported:** the channel-specific version. MD subpopulations and context-selective MD cells
  make channels plausible at the MD end, but nothing shows labelled-line VIP → SOM or SOM → branch
  wiring.
- **Realistic cross-talk:** with two channels in one neighbourhood, random wiring means about 50%
  cross-talk. That is the realistic baseline for VIP → SOM, and for SOM onto branches of the same type.
  - Our model tolerates about 7.5% VIP → SOM cross-talk, far below that. It matches Yang's own
    theoretical requirement (about 0.1), which has not been shown experimentally.
  - MD → VIP spill-over of 25% is plausible, since Mukherjee's targeting is only preferential.

**Ways to defend the model**
- Present the channels as functional specificity produced by plasticity, Yang's own mechanism.
- Map the two branches onto different dendritic domains (tuft vs oblique/basal), where SOM-subtype
  specificity is documented.
- Add control input directly onto SOM cells, which in Yang's analysis removes the need for sparse
  VIP → SOM wiring.
- Report how performance degrades up to about 50% cross-talk.

**Not verified:** Delevich 2015 MD → SOM strength (no full text); Jiang 2015 *Science* connection
probabilities (summary only); the secondhand "Lee et al." 63% VIP → SOM figure; Mukherjee mGRASP
effect sizes (no numbers in the text); Bloss 2016 DOI; Zhang 2025. All numbers come from mouse slices,
mostly V1 or PFC.
