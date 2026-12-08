"""
src/v2/plasticity.py
====================
Analytical calcium-based synaptic plasticity: Yang, Murray & Wang (2016),
*A dendritic disinhibitory circuit mechanism for pathway-specific gating*,
Nat. Commun. 7:12815, Methods p.12, Eqs. 32-35 (which restate Graupner & Brunel
2012, PNAS 109:3991, ref. 36, with slightly modified notation).

This replaces the continuous drho/dt double-well ODE (formerly
`model/equations.py:eqs_synapse_plasticity_template`, now commented out) with the
paper's closed-form epoch update: given the time the calcium trace spent above
each threshold during a stimulation epoch, return the post-epoch bistable state.

Equations, exactly as printed in the paper (verified against the PDF, not OCR).
Over an epoch the calcium trace spends time alpha_p above the potentiation
threshold theta_p and time alpha_d above the depression threshold theta_d
(alpha in seconds). With potentiation/depression strengths gamma_p, gamma_d
(units 1/s) the average potentiation and depression are

    Gp = gamma_p * alpha_p ,   Gd = gamma_d * alpha_d          (dimensionless)

and, writing E = exp(-(Gp + Gd) / tau),

    Eq. 32:  rho_bar    = Gp / (Gp + Gd)
    Eq. 33:  sigma_rho2 = sigma^2 * (alpha_p + alpha_d) / (Gp + Gd)
    Eq. 34:  U = 1/2 * ( 1 + erf( -(0.5 - rho_bar + rho_bar*E)
                                   / sqrt( sigma_rho2 * (1 - E^2) ) ) )
    Eq. 35:  D = 1/2 * ( 1 - erf( -(0.5 - rho_bar + (rho_bar - 1)*E)
                                   / sqrt( sigma_rho2 * (1 - E^2) ) ) )

where U is the long-term DOWN->UP switching probability and D the UP->DOWN
switching probability, sigma is the noise amplitude and tau the weight-change
time constant. The post-epoch weight (same page) is

    w_pre  = w0 + (w1 - w0) * rho_init
    w_post = w_pre * (1 - D) + (w1 - w_pre) * U

with, for convenience, w0 = 0 (DOWN) and w1 = 3 (UP) -- Yang's published values.
The bistable state is recovered as rho_new = (w_post - w0) / (w1 - w0), which is
the exact inverse of Model A's rho -> w map (equations.py:207
`w = w0 + (w1-w0)*rho`), so rho_new can be written straight back into the Brian 2
synapse.

Published Yang (2016) parameters (Methods p.12), used as the module defaults:
    sigma = 3.35,  tau = 346.36 s,  gamma_d = 39.949,  gamma_p = 177.552,
    theta_d = 1.0,  theta_p = 2.78,  w0 = 0,  w1 = 3,  rho* = 0.5.
"""
from __future__ import annotations
import numpy as np
from scipy.special import erf

# ---- Yang 2016 published constants (Methods p.12) ---------------------------
SIGMA    = 3.35        # noise amplitude
TAU      = 346.36      # s, synaptic-weight-change time constant
GAMMA_D  = 39.949      # depression strength gamma_d (1/s)
GAMMA_P  = 177.552     # potentiation strength gamma_p (1/s)
THETA_D  = 1.0         # depression (LTD) calcium threshold
THETA_P  = 2.78        # potentiation (LTP) calcium threshold
W0       = 0.0         # DOWN-state weight
W1       = 3.0         # UP-state weight (Yang's value; see docs/reports/gamma_tau_analysis.md 2b.1)
RHO_STAR = 0.5         # unstable fixed point / decision barrier

_TINY = 1e-12


def yang_synapse_update(alpha_d, alpha_p, rho_init=RHO_STAR,
                        sigma=SIGMA, tau=TAU, gamma_d=GAMMA_D, gamma_p=GAMMA_P,
                        w0=W0, w1=W1, rho_star=RHO_STAR):
    """One analytical epoch update per Yang 2016 Eqs. 32-35 (Methods p.12).

    Parameters
    ----------
    alpha_d, alpha_p : float
        Seconds the epoch's calcium trace spent above theta_d and theta_p.
    rho_init : float
        Bistable UP-occupancy state before this epoch, in [0, 1].
    sigma, tau, gamma_d, gamma_p, w0, w1, rho_star : float
        Yang's published parameters; overridable for sweeps. `rho_star` is the
        barrier location inside the erf arguments (0.5 in the paper).

    Returns
    -------
    dict with keys:
        U, D        : Eq. 34 / Eq. 35 switching probabilities
        rho_bar     : Eq. 32 fixed point (nan if no calcium activity)
        sigma_rho2  : Eq. 33 variance
        w_pre, w_post : weights before/after the epoch
        rho_new     : (w_post - w0) / (w1 - w0), ready to write back to Brian 2

    Notes
    -----
    If the calcium trace never crosses either threshold (Gp + Gd == 0, i.e. a
    silent/shunted synapse) there is no drift and no gated noise, so the state is
    held: U = D = 0, rho_new = rho_init. This matches the gated-noise behaviour
    of the superseded ODE (a silent synapse must not random-walk).
    """
    Gp = gamma_p * alpha_p
    Gd = gamma_d * alpha_d
    total = Gp + Gd
    w_pre = w0 + (w1 - w0) * rho_init

    if total < _TINY or (alpha_p + alpha_d) < _TINY:
        return dict(U=0.0, D=0.0, rho_bar=float('nan'), sigma_rho2=0.0,
                    w_pre=float(w_pre), w_post=float(w_pre), rho_new=float(rho_init))

    rho_bar    = Gp / total                                   # Eq. 32
    sigma_rho2 = sigma * sigma * (alpha_p + alpha_d) / total   # Eq. 33
    E   = np.exp(-total / tau)
    var = sigma_rho2 * (1.0 - E * E)                           # denominator variance
    denom = np.sqrt(var) if var > _TINY else _TINY

    argU = -(rho_star - rho_bar + rho_bar * E) / denom
    argD = -(rho_star - rho_bar + (rho_bar - 1.0) * E) / denom
    U = 0.5 * (1.0 + erf(argU))                               # Eq. 34
    D = 0.5 * (1.0 - erf(argD))                               # Eq. 35

    # Expected UP-occupancy after the epoch: stay UP with prob (1-D), switch DOWN->UP with
    # prob U. General form w0 + (w1-w0)*[rho(1-D) + (1-rho)U]; Yang's printed form
    # w_pre(1-D) + (w1-w_pre)U is the w0 = 0 special case (audit 2026-11-01: the printed
    # form was used directly, which is wrong if w0 is overridden, e.g. via model_explorer).
    rho_new = rho_init * (1.0 - D) + (1.0 - rho_init) * U
    w_post  = w0 + (w1 - w0) * rho_new
    # Numerical guard: U, D in [0,1] keep rho_new in [0,1] up to rounding.
    rho_new = float(np.clip(rho_new, 0.0, 1.0))
    return dict(U=float(U), D=float(D), rho_bar=float(rho_bar),
                sigma_rho2=float(sigma_rho2), w_pre=float(w_pre),
                w_post=float(w_post), rho_new=rho_new)


def alpha_above_threshold(ca_trace, dt, theta):
    """Seconds a calcium trace spends above `theta`.

    `ca_trace` is a 1-D array sampled every `dt` seconds (the c_total trace of a
    single synapse over one epoch). alpha = (# samples above theta) * dt. This is
    the discrete counterpart of Yang's "time the calcium trace spends above the
    threshold" and is what feeds `yang_synapse_update`.
    """
    ca = np.asarray(ca_trace)
    return float(np.count_nonzero(ca > theta) * dt)


def rho_new(alpha_d, alpha_p, rho_init=RHO_STAR, **kw):
    """Convenience wrapper returning only the post-epoch rho."""
    return yang_synapse_update(alpha_d, alpha_p, rho_init, **kw)['rho_new']


if __name__ == '__main__':
    # Smoke test at Phase-1's measured operating points (docs/formula_comparison.py).
    for name, (ad, ap) in [('inhibited', (0.9751, 0.0)), ('free', (2.9693, 2.8637))]:
        r = yang_synapse_update(ad, ap, 0.5)
        print(f"{name:10s} alpha_d={ad:.3f} alpha_p={ap:.3f} -> "
              f"U={r['U']:.4f} D={r['D']:.4f} rho_new={r['rho_new']:.4f} w_post={r['w_post']:.4f}")


class ContinuousYangUpdate:
    """Yang Eqs. 32-35 WITHOUT the per-epoch reset (2026-12-07, PLAN_robustness.md step 8).

    Why. Eqs. 32-35 give the switching probabilities of ONE continuous stimulation protocol.
    Their derivation (Graupner & Brunel 2012): during stimulation the efficacy of a synapse that
    started DOWN (0) or UP (1) drifts towards rho_bar and diffuses, a Gaussian with mean
    rho_bar + (x0 - rho_bar) E and spread sigma_rho2 (1 - E^2), E = exp(-(Gp + Gd)/tau); when the
    stimulation ends the bistable dynamics settle it UP if it is above rho* (U, D = Gaussian tail
    probabilities, erf without sqrt(2) as printed). Applying the formula afresh every 3-s epoch
    resets the drifting efficacy to 0 or 1 each time, which erases slow drift (inhibited-branch
    depression: w 1.00 with 3-s updates vs 0.48 with one 300-s update).

    Fix. Per synapse, carry the two Gaussians (from DOWN: mean m_lo; from UP: mean m_hi; shared
    spread W) across consecutive DRIVEN epochs, propagating them exactly (an Ornstein-Uhlenbeck
    process with piecewise-constant drive composes in closed form):
        m <- rho_bar + (m - rho_bar) E,     W <- W E^2 + sigma_rho2 (1 - E^2).
    The stretch is committed (rho <- rho (1 - D) + (1 - rho) U, Gaussians reset) when the synapse's
    stimulation ends: the first epoch in which its presynaptic input is silent (`active` False).
    An active synapse whose calcium happens not to cross a threshold in one epoch (sparse crossings
    on an inhibited branch) stays pending -- committing it there re-introduces the reset artefact
    (first version, 2026-12-07: inhibited-branch w stalled at 0.90 instead of ~0.5).
    Without `active`, a synapse counts as stimulated while its calcium crosses a threshold.
    The weight used during the run is the provisional value rho (1 - D) + (1 - rho) U.
    Properties (tests/test_continuous_plasticity.py):
      * one epoch from a fresh state == yang_synapse_update exactly;
      * n epochs of constant drive == one epoch of n times the length (any n);
      * a synapse that is never driven never changes.
    """

    def __init__(self, rho_init, sigma=SIGMA, tau=TAU, gamma_d=GAMMA_D, gamma_p=GAMMA_P, rho_star=RHO_STAR):
        self.rho = np.array(rho_init, dtype=float).copy()          # committed UP occupancy
        self.m_lo = np.zeros_like(self.rho)                          # drifting state, started DOWN
        self.m_hi = np.ones_like(self.rho)                           # drifting state, started UP
        self.W = np.zeros_like(self.rho)                             # spread (Yang's sigma_rho2 (1 - E^2))
        self.sigma, self.tau, self.gamma_d, self.gamma_p, self.rho_star = sigma, tau, gamma_d, gamma_p, rho_star

    def provisional(self):
        """UP occupancy if the stimulation stopped now."""
        rho = self.rho.copy()
        on = self.W > _TINY
        if np.any(on):
            sd = np.sqrt(self.W[on])
            U = 0.5 * (1.0 + erf((self.m_lo[on] - self.rho_star) / sd))
            D = 0.5 * (1.0 - erf((self.m_hi[on] - self.rho_star) / sd))
            rho[on] = np.clip(self.rho[on] * (1.0 - D) + (1.0 - self.rho[on]) * U, 0.0, 1.0)
        return rho

    def commit(self):
        """Commit every pending stretch now (used by plasticity_update='continuous_switch' at each
        context switch, a check on the commit rule; PLAN_robustness.md step 8b)."""
        pend = self.W > _TINY
        if np.any(pend):
            self.rho[pend] = self.provisional()[pend]
            self.m_lo[pend], self.m_hi[pend], self.W[pend] = 0.0, 1.0, 0.0
        return self.rho.copy()

    def step(self, alpha_d, alpha_p, active=None):
        """Advance one epoch given each synapse's time above theta_d / theta_p (s) and, if known,
        whether its presynaptic input was on (`active`, bool array). Returns the provisional rho
        to write into the simulation."""
        ad = np.asarray(alpha_d, float); ap = np.asarray(alpha_p, float)
        Gp, Gd = self.gamma_p * ap, self.gamma_d * ad
        tot = Gp + Gd
        driven = (tot > _TINY) & ((ap + ad) > _TINY)
        stimulated = driven if active is None else np.asarray(active, bool)
        # stimulation ended for synapses with a pending stretch: commit, then start afresh
        ended = (~stimulated) & (self.W > _TINY)
        if np.any(ended):
            self.rho[ended] = self.provisional()[ended]
            self.m_lo[ended], self.m_hi[ended], self.W[ended] = 0.0, 1.0, 0.0
        if np.any(driven):
            t = tot[driven]
            rb = Gp[driven] / t
            s2 = self.sigma ** 2 * (ap[driven] + ad[driven]) / t
            E = np.exp(-t / self.tau)
            self.m_lo[driven] = rb + (self.m_lo[driven] - rb) * E
            self.m_hi[driven] = rb + (self.m_hi[driven] - rb) * E
            self.W[driven] = self.W[driven] * E * E + s2 * (1.0 - E * E)
        return self.provisional()
