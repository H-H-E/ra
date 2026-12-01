"""Compare a two-twist order signature with independent fading traces. Requires NumPy."""
from itertools import product
from math import exp

import numpy as np

from footpoint_order import twist


def signed_order_contrast(readout, amplitude):
    """Extract the order difference that changes sign if either write is reversed."""
    total = 0.0
    for u_sign, v_sign in product((-1, 1), repeat=2):
        u, v = u_sign * amplitude, v_sign * amplitude
        total += u_sign * v_sign * (readout(u, v, "UV") - readout(u, v, "VU"))
    return total / 4


def endpoint_x(u, v, order, separation=1.0):
    point = np.zeros(2)
    centers = {"U": -separation / 2, "V": separation / 2}
    angles = {"U": u, "V": -v}
    for name in order:
        point = twist(point, centers[name], angles[name])
    return point[0]


def fading_traces(u, v, order):
    # Each write excites its own scalar state. Only the first state decays before sampling.
    return (0.8*u, v) if order == "UV" else (u, 0.5*v)


def additive(u, v, order):
    x, y = fading_traces(u, v, order)
    return x + y


def multiplicative(u, v, order):
    x, y = fading_traces(u, v, order)
    return x * y


def main():
    print("order contrast / amplitude squared")
    print("amplitude     endpoint x     additive     multiplicative")
    for amp in (0.20, 0.10, 0.05, 0.025):
        geometry, linear, nonlinear = [
            signed_order_contrast(f, amp) / amp**2
            for f in (endpoint_x, additive, multiplicative)
        ]
        print(f"{amp:9.3f} {geometry:14.7f} {linear:12.7f} {nonlinear:17.7f}")
        assert abs(linear) < 1e-12
        assert abs(nonlinear - 0.3) < 1e-12

    # At the midpoint the local flow bracket is (d * exp(-d**2/4), 0).
    # d is the center separation in twist widths. Each write has unit peak angular speed.
    for separation in (0.0, 0.5, 1.0, 2.0):
        def sample(u, v, order):
            return endpoint_x(u, v, order, separation)
        amp = 0.001
        observed = signed_order_contrast(sample, amp) / amp**2
        predicted = separation * exp(-separation**2/4)
        assert abs(observed - predicted) < 1e-6, (separation, observed, predicted)
    print(f"Weak-write endpoint coefficient at one width: {exp(-0.25):.7f}")


if __name__ == "__main__":
    main()
