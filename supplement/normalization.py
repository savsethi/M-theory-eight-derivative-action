"""Match the isolated Weil anomaly amplitude to the signed physical Ward tensor."""

from itertools import combinations
import json
from pathlib import Path
import sys

import sympy as sp


from check_component import bispinor_to_covector, inner, scale
from check_cubic_phase import (
    ANGLE, GAMMA, REFERENCE, SQUARE, bracket, clifford_frame, lower,
    mhv_coefficient, scalar_wave,
)
from check_five_point import spin_seven_volume_form
from check_mixed_component import (
    covariant_fock_waves,
    middle_coefficient,
    spinors_for_momentum,
    t8_four_graviton,
)


def metric_dot(p, q):
    return -p[0] * q[0] + sum(a * b for a, b in zip(p[1:], q[1:]))


def anomaly_contact(momenta):
    assert all(metric_dot(p, p) == 0 for p in momenta)
    assert all(sum(column) == 0 for column in zip(*momenta))
    delta = sp.det(sp.Matrix(momenta[:4]))
    sigma = sum(metric_dot(momenta[0], momenta[j]) *
                metric_dot(*(momenta[k] for k in range(1, 4) if k != j))
                for j in range(1, 4))
    assert delta != 0 and sigma != 0
    return delta, sigma, delta * sigma / 2


def raise_momentum(covector):
    return (-covector[0], *covector[1:])


def reconstruct_covector(left, right):
    momentum = bispinor_to_covector(left, right)
    return tuple(sp.simplify(momentum.get((i,), 0)) for i in range(4))


def spinors_for_covector(covector):
    # The Pauli factorization takes vector components. The cubic inverse
    # and the oriented exterior contact both use covector components.
    left, right = spinors_for_momentum(raise_momentum(covector))
    assert reconstruct_covector(left, right) == tuple(covector)
    return left, right


def ward_value(spinors, waves, cayley, phase):
    left, right = zip(*spinors)
    assert sum((v * w.T for v, w in zip(left, right)), sp.zeros(2)).applyfunc(
        sp.simplify) == sp.zeros(2)
    coefficient, angle, square = middle_coefficient(left, right, waves, cayley)
    wave_norm2 = [sum(v**2 for v in wave.values()) for wave in waves]
    raw = sp.simplify(
        coefficient * sp.sqrt(7) * square**4 / (angle**4 * sp.sqrt(14 * sp.prod(wave_norm2)))
    )
    return raw, sp.simplify(phase * raw)


def fixture(momenta, waves, cayley, phase):
    ward_raw, ward_signed = ward_value(
        [spinors_for_covector(p) for p in momenta], waves, cayley, phase
    )
    delta, sigma, characteristic = anomaly_contact(momenta)
    assert ward_signed != 0
    beta_ratio_stripping_2pi4 = sp.simplify(characteristic / (192 * ward_signed))
    return {
        "momenta": momenta, "wedge_determinant": str(delta), "sigma": str(sigma),
        "C_Q8": str(characteristic),
        "raw_M5_per_b4": str(ward_raw), "physical_M5_per_b4": str(ward_signed),
        "b4_over_beta_times_2pi4": str(beta_ratio_stripping_2pi4),
    }


def metric_trace_cubic(cayley):
    """Calibrate the trace sign with the leading reduced vector kinetic term."""
    p2, p3 = [bispinor_to_covector(angle, SQUARE) for angle in ANGLE[1:]]
    e2, e3 = [
        scale(bispinor_to_covector(angle, REFERENCE),
              sp.sqrt(2) / bracket(SQUARE, REFERENCE))
        for angle in ANGLE[1:]
    ]
    strength_product = -2 * (inner(p2, p3) * inner(e2, e3) -
                             inner(p2, e3) * inner(p3, e2))
    # -e^(9 rho/7) F^2/4, phi=3 rho/sqrt(7), and sqrt(2) kappa
    # from three unit kinetic waves and the common action prefactor.
    action = sp.simplify(-3 * sp.sqrt(2) * strength_product / (2 * sp.sqrt(7)))
    vector = {(): 1}
    for _ in range(3):
        vector = lower(4, vector)
    vector = scale(vector, 1 / (3 * sp.sqrt(2)))
    raw_trace = scale(cayley, 1 / sp.sqrt(14))
    raw_ward = mhv_coefficient([raw_trace, vector, vector])
    positive_trace_ward = mhv_coefficient([scale(raw_trace, -1), vector, vector])
    assert raw_ward == 6 * sp.sqrt(14) / 7
    assert action == positive_trace_ward == -6 * sp.sqrt(14) / 7
    return {"action_per_kappa": str(action), "raw_Cayley_Ward": str(raw_ward),
            "negative_Cayley_Ward": str(positive_trace_ward)}



def main():
    waves, _, trace_wave = covariant_fock_waves()
    cayley = spin_seven_volume_form()
    assert clifford_frame() == GAMMA
    raw_scalar = {key: value / sp.sqrt(288) for key, value in waves[-1].items()}
    assert raw_scalar == scalar_wave(8, 9, 10)
    assert sum(cayley.get(key, 0) * value for wave in trace_wave for key, value in wave.items()) == -84
    assert t8_four_graviton() == 96
    trace_cubic = metric_trace_cubic(cayley)

    old = [(8, 0, 0, 8), (8, 0, 0, -8), (-6, -6, 0, 0), (-5, 3, -4, 0), (-5, 3, 4, 0)]
    new = [(15, 0, 0, 15), (15, 0, 0, -15), (-5, -5, 0, 0), (-12, 0, -12, 0), (-13, 5, 12, 0)]
    assert len({metric_dot(new[i], new[j]) for i, j in combinations(range(5), 2)}) > 3
    raw_receipts = [fixture(p, waves, cayley, sp.I) for p in (old, new)]
    positive_trace_cayley = {key: -value for key, value in cayley.items()}
    receipts = [fixture(p, waves, positive_trace_cayley, sp.I) for p in (old, new)]
    assert {r["b4_over_beta_times_2pi4"] for r in receipts} == {"-1/768"}
    assert {r["b4_over_beta_times_2pi4"] for r in raw_receipts} == {"1/768"}
    reversed_form = fixture(new, waves, positive_trace_cayley, -sp.I)
    assert reversed_form["b4_over_beta_times_2pi4"] == "1/768"
    left, right = zip(*(spinors_for_covector(p) for p in new))
    assert middle_coefficient(left, right, waves, {})[0] == 0

    # The historical map preserves all Gram data but reverses the
    # four-covector orientation and the calibrated odd Ward component.
    orientation_controls = []
    for momenta, receipt in zip((old, new), receipts):
        bad_spinors = [spinors_for_momentum(p) for p in momenta]
        reflected = [reconstruct_covector(*pair) for pair in bad_spinors]
        assert reflected == [raise_momentum(p) for p in momenta]
        assert all(metric_dot(p, q) == metric_dot(r, s)
                   for (p, r) in zip(momenta, reflected)
                   for (q, s) in zip(momenta, reflected))
        delta, sigma, contact = anomaly_contact(momenta)
        assert anomaly_contact(reflected) == (-delta, sigma, -contact)
        _, historical_ward = ward_value(bad_spinors, waves, positive_trace_cayley, sp.I)
        assert historical_ward == -sp.sympify(receipt["physical_M5_per_b4"])
        historical_ratio = sp.simplify(contact / (192 * historical_ward))
        assert historical_ratio == sp.Rational(1, 768)
        orientation_controls.append({
            "historical_round_trip_determinant": -1,
            "gram_invariants_preserved": True,
            "historical_ward_with_original_exterior_contact_ratio": str(historical_ratio),
        })

    # Independent IIA genus-one coefficient ratio, Liu–Minasian (2.44).
    loop_t8 = (2 * sp.pi)**2 / (9 * 2**13)
    loop_beta = -(2 * sp.pi)**6
    independent_ratio = sp.simplify(96 * loop_t8 * (2 * sp.pi)**4 / loop_beta)
    assert independent_ratio == sp.Rational(-1, 768)
    b4_ratio = sp.Rational(receipts[0]["b4_over_beta_times_2pi4"])
    assert b4_ratio == independent_ratio
    assert b4_ratio / 96 == sp.Rational(-1, 73728)
    receipt = {
        "domain": "weight-eight local Weil invariant, pure-metric one-form probe",
        "scalar_map_matches_independent_cubic_calibration": True,
        "physical_three_form_phase": "+i",
        "unit_t8_four_graviton_coefficient": 96,
        "positive_metric_trace_cubic": trace_cubic,
        "calibrated_trace_fixtures": receipts,
        "raw_Cayley_fixtures": raw_receipts,
        "reversing_only_form_phase_ratio": reversed_form["b4_over_beta_times_2pi4"],
        "one_loop_IIA_benchmark_ratio": str(independent_ratio),
        "magnitude_b4_over_beta_times_2pi4": "1/768",
        "signed_cross_convention_match": True,
        "momentum_convention": "covector tuples in both the Ward and exterior contact",
        "covector_round_trip_all_legs": True,
        "historical_orientation_controls": orientation_controls,
        "b4_over_beta_times_2pi4": str(b4_ratio),
        "t8_over_beta_times_2pi4": str(b4_ratio / 96),
    }
    print(json.dumps(receipt, indent=2))


if __name__ == "__main__":
    main()
