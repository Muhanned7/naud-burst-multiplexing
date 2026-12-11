"""Behavioural checks for the dendrite-only model. Run with:  pytest -q"""

import sys
from pathlib import Path

import numpy as np
import pytest
from brian2 import ms, nS, pA

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))
from dendrite import (  # noqa: E402
    DENDRITE_PARAMS,
    bap,
    plateau_intervals,
    sigmoid,
    simulate_dendrite,
    step,
)


def test_sigmoid_midpoint_and_bounds():
    assert abs(float(sigmoid(-38.0)) - 0.5) < 1e-12
    assert float(sigmoid(-70.0)) < 0.01
    assert float(sigmoid(0.0)) > 0.99
    vals = sigmoid([-70.0, -50.0, -38.0, -20.0, 0.0])
    assert np.all(np.diff(vals) > 0)


def test_bap_pulse_window_and_amplitude():
    amp = float(DENDRITE_PARAMS["c_d"] / pA)
    pulse = bap(50 * ms, 100 * ms)
    t = np.arange(len(pulse)) * 0.1
    expected_mask = (t >= 50.5) & (t < 52.5)
    assert np.sum(expected_mask) == 20
    assert np.all(pulse[expected_mask] == amp)
    assert np.all(pulse[~expected_mask] == 0.0)

    two = bap([20 * ms, 60 * ms], 100 * ms)
    assert np.sum(two == amp) == 40
    assert np.all(two[(t >= 20.5) & (t < 22.5)] == amp)
    assert np.all(two[(t >= 60.5) & (t < 62.5)] == amp)


def test_rest_stays_near_E_L_without_plateau():
    r = simulate_dendrite(np.zeros(2000))
    assert r["u"].min() >= -70.5
    assert r["u"].max() <= -69.0
    assert plateau_intervals(r) == []


def test_coincidence_detection_bap_plus_priming():
    duration = 200 * ms
    bap_only = simulate_dendrite(np.zeros(2000), bap(80 * ms, duration))
    primed_only = simulate_dendrite(step(300, 0 * ms, duration, duration))
    coincident = simulate_dendrite(step(300, 0 * ms, duration, duration), bap(80 * ms, duration))

    assert plateau_intervals(bap_only) == []
    assert plateau_intervals(primed_only) == []

    ivs = plateau_intervals(coincident)
    assert len(ivs) == 1
    start, stop = ivs[0]
    assert start > 80.0
    assert 15.0 < (stop - start) < 60.0
    assert coincident["u"][-1] < -50.0
    assert coincident["f"][-1] < 0.5
    assert coincident["I_to_soma"].max() > 1000.0


def test_adaptation_terminates_plateau():
    duration = 200 * ms
    I_d = step(200, 0 * ms, duration, duration)
    I_b = bap(80 * ms, duration)

    latched = simulate_dendrite(I_d, I_b, params={"a_w_d": 0 * nS})
    adapted = simulate_dendrite(I_d, I_b)

    assert latched["f"][-1] > 0.5
    assert latched["u"][-1] > -30.0
    assert adapted["f"][-1] < 0.5


def test_strong_top_down_input_triggers_plateau_without_bap():
    duration = 200 * ms
    r = simulate_dendrite(step(600, 0 * ms, duration, duration))
    assert len(plateau_intervals(r)) >= 1
    assert r["u"].max() > -20.0


def test_mismatched_bap_length_raises():
    with pytest.raises(ValueError):
        simulate_dendrite(np.zeros(100), np.zeros(50))
