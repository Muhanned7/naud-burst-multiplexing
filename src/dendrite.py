"""Dendritic compartment on its own: regenerative Ca2+-like plateau + adaptation.

This is step 2 of building the two-compartment neuron (docs/model.md §2).
The soma is not simulated here. Instead, a somatic spike's backpropagating
action potential (bAP) is injected as a rectangular pulse via `bap()`, and we
inspect the current `I_to_soma = g_s * f(u_d)` that the dendrite would send
back to the soma.

    f(u_d) = 1 / (1 + exp(-(u_d - E_d) / D_d))
    du_d/dt = -(u_d - E_L)/tau_d + (g_d*f(u_d) + I_bap + I_d + I_noise + w_d)/C_d
    dw_d/dt = (-w_d + a_w_d*(u_d - E_L))/tau_w_d

Parameter values: docs/model.md §4 (Naud & Sprekeler 2018, via Vercruysse et al. 2021 code).
"""

import numpy as np
import brian2 as b2
from brian2 import ms, mV, pA, pF, nS

# Pure-Python code generation: slower than Cython, but needs no C++ compiler (works out of the box on Windows).
b2.prefs.codegen.target = "numpy"

DENDRITE_PARAMS = {
    "tau_d": 7.0 * ms,       # membrane time constant
    "C_d": 170.0 * pF,       # capacitance
    "E_L": -70.0 * mV,       # resting potential
    "g_d": 1200.0 * pA,      # regenerative Ca2+-like plateau current amplitude
    "c_d": 2600.0 * pA,      # bAP pulse amplitude
    "bap_delay": 0.5 * ms,   # delay from somatic spike to bAP arrival
    "bap_width": 2.0 * ms,   # bAP pulse duration (0.5-2.5 ms after spike)
    "E_d": -38.0 * mV,       # sigmoid midpoint
    "D_d": 6.0 * mV,         # sigmoid slope
    "a_w_d": -13.0 * nS,     # subthreshold adaptation conductance (negative = plateau brake)
    "tau_w_d": 30.0 * ms,    # adaptation time constant
    "g_s": 1300.0 * pA,      # dendrite-to-soma coupling amplitude (for I_to_soma readout)
}

DT = 0.1 * ms


# ---------------------------------------------------------------- input helpers
# Self-contained so notebooks work if only dendrite.py is uploaded to Colab.

def n_steps(duration, dt=DT):
    return int(round(duration / dt))


def step(amplitude_pA, start, stop, duration, dt=DT):
    """Constant current of `amplitude_pA` between `start` and `stop`, zero elsewhere."""
    t = np.arange(n_steps(duration, dt)) * float(dt / ms)
    return np.where((t >= float(start / ms)) & (t < float(stop / ms)), amplitude_pA, 0.0)


def bap(spike_times, duration, amplitude_pA=None, delay=None, width=None, dt=DT):
    """Rectangular bAP current pulse(s) K(t - t_s) following somatic spike time(s).

    Each spike at t_s produces a pulse of `amplitude_pA` (default c_d = 2600 pA)
    over [t_s + delay, t_s + delay + width).
    """
    amp = float(DENDRITE_PARAMS["c_d"] / pA) if amplitude_pA is None else float(amplitude_pA)
    delay_ms = float((DENDRITE_PARAMS["bap_delay"] if delay is None else delay) / ms)
    width_ms = float((DENDRITE_PARAMS["bap_width"] if width is None else width) / ms)

    t = np.arange(n_steps(duration, dt)) * float(dt / ms)
    out = np.zeros_like(t)
    times = [spike_times] if np.ndim(spike_times) == 0 else spike_times
    for t_s in times:
        t_s_ms = float(t_s / ms)
        mask = (t >= t_s_ms + delay_ms) & (t < t_s_ms + delay_ms + width_ms)
        out[mask] = amp
    return out


# ---------------------------------------------------------------- simulation

def simulate_dendrite(
    I_d_pA,
    I_bap_pA=None,
    dt=DT,
    params=None,
    sigma_noise_pA=0.0,
    tau_ou=2.0 * ms,
    u0=None,
    w0=None,
    seed=0,
):
    """Simulate one dendritic compartment.

    Parameters
    ----------
    I_d_pA : 1-D array
        Top-down dendritic input current in pA, one value per time step.
    I_bap_pA : 1-D array, optional
        bAP current in pA, same length as `I_d_pA` (default: zeros). Build with `bap()`.
    params : dict, optional
        Overrides for DENDRITE_PARAMS, e.g. {"a_w_d": 0 * nS} to turn off adaptation.
    sigma_noise_pA : float
        Standard deviation of Ornstein-Uhlenbeck background noise (0 = deterministic).
    u0, w0 : Brian2 quantities, optional
        Initial dendritic voltage and adaptation current (defaults: E_L and 0 pA).
    seed : int
        Random seed, so noisy runs are reproducible.

    Returns
    -------
    dict with numpy arrays: t (ms), u (mV), w (pA), f (0..1), I_to_soma (pA), I_d (pA), I_bap (pA).
    """
    p = {**DENDRITE_PARAMS, **(params or {})}
    I_d_pA = np.asarray(I_d_pA, dtype=float)
    if I_bap_pA is None:
        I_bap_pA = np.zeros_like(I_d_pA)
    else:
        I_bap_pA = np.asarray(I_bap_pA, dtype=float)
        if len(I_bap_pA) != len(I_d_pA):
            raise ValueError(
                f"I_bap_pA length ({len(I_bap_pA)}) must match I_d_pA length ({len(I_d_pA)})"
            )

    duration = len(I_d_pA) * dt

    b2.start_scope()
    b2.seed(seed)
    b2.defaultclock.dt = dt

    I_d = b2.TimedArray(I_d_pA * pA, dt=dt)
    I_bap = b2.TimedArray(I_bap_pA * pA, dt=dt)
    namespace = {
        **p,
        "I_d": I_d,
        "I_bap": I_bap,
        "sigma": sigma_noise_pA * pA,
        "tau_ou": tau_ou,
    }

    eqs = """
    f_u = 1.0 / (1.0 + exp(-(u - E_d) / D_d)) : 1
    du/dt = -(u - E_L)/tau_d + (g_d*f_u + I_bap(t) + I_d(t) + I_noise + w)/C_d : volt
    dw/dt = (-w + a_w_d*(u - E_L))/tau_w_d : amp
    dI_noise/dt = -I_noise/tau_ou + sigma*sqrt(2/tau_ou)*xi : amp
    """
    neuron = b2.NeuronGroup(1, eqs, method="euler", namespace=namespace)
    neuron.u = p["E_L"] if u0 is None else u0
    neuron.w = 0.0 * pA if w0 is None else w0

    state = b2.StateMonitor(neuron, ["u", "w", "f_u"], record=0)
    b2.run(duration, namespace=namespace)

    f = np.asarray(state.f_u[0])
    return {
        "t": np.asarray(state.t / ms),
        "u": np.asarray(state.u[0] / mV),
        "w": np.asarray(state.w[0] / pA),
        "f": f,
        "I_to_soma": float(p["g_s"] / pA) * f,
        "I_d": I_d_pA,
        "I_bap": I_bap_pA,
    }


# ---------------------------------------------------------------- analysis helpers

def sigmoid(u_mV, params=None):
    """Dendritic nonlinearity f(u_d) = 1 / (1 + exp(-(u_d - E_d) / D_d))."""
    p = {**DENDRITE_PARAMS, **(params or {})}
    E_d = float(p["E_d"] / mV)
    D_d = float(p["D_d"] / mV)
    return 1.0 / (1.0 + np.exp(-(np.asarray(u_mV, dtype=float) - E_d) / D_d))


def nullclines(u_mV, I_d_pA=0.0, params=None):
    """Return (w_u_null_pA, w_w_null_pA) along voltage grid `u_mV` for constant `I_d_pA`."""
    p = {**DENDRITE_PARAMS, **(params or {})}
    u = np.asarray(u_mV, dtype=float)
    E_L = float(p["E_L"] / mV)
    g_L_nS = float((p["C_d"] / p["tau_d"]) / nS)
    g_d_pA = float(p["g_d"] / pA)
    a_w_d_nS = float(p["a_w_d"] / nS)

    w_u_null_pA = g_L_nS * (u - E_L) - g_d_pA * sigmoid(u, p) - I_d_pA
    w_w_null_pA = a_w_d_nS * (u - E_L)
    return w_u_null_pA, w_w_null_pA


def plateau_intervals(result, threshold=0.5):
    """Return list of (start_ms, stop_ms) intervals where f(u_d) >= `threshold`."""
    t = result["t"]
    active = np.asarray(result["f"]) >= threshold
    if len(t) == 0 or not np.any(active):
        return []

    edges = np.diff(np.pad(active.astype(int), 1))
    starts = np.flatnonzero(edges == 1)
    ends = np.flatnonzero(edges == -1)
    return [
        (float(t[s]), float(t[e]) if e < len(t) else float(t[-1]))
        for s, e in zip(starts, ends)
    ]
