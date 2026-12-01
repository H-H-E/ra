"""Endpoint maps for two prescribed boundary vortices. Length is in Gaussian widths."""
import numpy as np


def grid(size):
    axis = -2 + (np.arange(size) + 0.5) * 4/size
    return np.stack(np.meshgrid(axis, axis), axis=-1)


def twist(points, center_x, amplitude):
    """Exact time-one flow: radius stays constant and angular velocity depends on radius."""
    rel = points - [center_x, 0]
    angle = amplitude * np.exp(-np.sum(rel**2, axis=-1) / 2)
    x, y = rel[..., 0], rel[..., 1]
    return np.stack([np.cos(angle)*x - np.sin(angle)*y + center_x,
                     np.sin(angle)*x + np.cos(angle)*y], axis=-1)


def maps(points, separation, amplitude=1.25):
    left, right = -separation/2, separation/2
    ab = twist(twist(points, left, amplitude), right, -amplitude)
    ba = twist(twist(points, right, -amplitude), left, amplitude)
    return ab, ba


def velocity(points, center_x, amplitude):
    rel = points - [center_x, 0]
    omega = amplitude * np.exp(-np.sum(rel**2, axis=-1) / 2)
    return omega[..., None] * np.stack([-rel[..., 1], rel[..., 0]], axis=-1)


def numerical_twist(points, center_x, amplitude, steps=100):
    dt = 1/steps
    for _ in range(steps):
        first = velocity(points, center_x, amplitude)
        second = velocity(points + dt*first/2, center_x, amplitude)
        third = velocity(points + dt*second/2, center_x, amplitude)
        fourth = velocity(points + dt*third, center_x, amplitude)
        points = points + dt * (first + 2*second + 2*third + fourth) / 6
    return points


def main():
    print("grid   separation   RMS endpoint distance (twist widths)")
    for size in (80, 160, 320):
        points = grid(size)
        for sep in (0, 0.5, 1, 2, 4):
            ab, ba = maps(points, sep)
            rms = np.sqrt(np.mean(np.sum((ab-ba)**2, axis=-1)))
            print(f"{size:4} {sep:12.1f} {rms:17.10g}")
            if sep == 0:
                assert np.max(np.abs(ab-ba)) < 1e-12
    points = grid(12)
    reference = maps(points, 1)[0]
    integrated = numerical_twist(numerical_twist(points, -0.5, 1.25), 0.5, -1.25)
    discrepancy = np.max(np.linalg.norm(reference - integrated, axis=-1))
    print(f"Maximum endpoint error versus RK4 on a 12 x 12 grid: {discrepancy:.3g}")
    assert discrepancy < 1e-8


if __name__ == "__main__":
    main()
