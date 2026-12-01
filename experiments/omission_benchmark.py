"""Autoresearch benchmark of the missing-pulse reversal control. Requires NumPy."""
import argparse
import json
from dataclasses import dataclass

import numpy as np


# Slot convention and acoustic parameters match echo_control.py.
SAMPLES = 40
NOISE = 0.55
LAGS = np.array([0, 4, 5, 6, 7, 8])
DIRECT, ECHO, SECONDARY = 0.7, 0.3, 0.12
CANDIDATES = ["direct", "shared-echo", "local-echo", "local-multipath"]
SLOTS = (5, 6, 7)
CELLS = [(0, 6), (1, 5), (0, 5), (1, 6)]  # (reverse cue mapping?, physical delay)
DEVELOPMENT = range(69000, 69004)
CONFIRMATION = range(73000, 73016)
WINDOW = 2 * np.pi * np.arange(SAMPLES) / SAMPLES
FOURIER = np.exp(-1j * np.outer(WINDOW, [2, 5])) / SAMPLES


def rng_for(seed, *keys):
    return np.random.default_rng(np.random.SeedSequence([seed, *keys]))


def broadband(seed, stream, cell, delay, secondary):
    """Independent calibration or test record, cropped to remove boundary transients."""
    rng = rng_for(seed, stream, cell, int(secondary > 0))
    count = 4096
    lead = max(LAGS) * SAMPLES
    drive = rng.normal(size=count + lead)
    taps = np.stack([drive[lead-lag*SAMPLES:lead-lag*SAMPLES+count] for lag in LAGS], axis=1)
    coeff = np.zeros(len(LAGS))
    coeff[0] = DIRECT
    coeff[LAGS == delay] = ECHO
    coeff[LAGS == 11-delay] = secondary
    y = taps @ coeff + rng.normal(scale=NOISE, size=count)
    return taps, y


def fits(taps, y, columns):
    result = np.zeros(len(LAGS))
    result[columns] = np.linalg.lstsq(taps[:, columns], y, rcond=None)[0]
    return result


def single_echo(taps, y):
    # Select the lag with least calibration error after fitting its gain and direct gain.
    candidates = [fits(taps, y, [0, column]) for column in range(1, len(LAGS))]
    return min(candidates, key=lambda gains: np.mean((y - taps @ gains)**2))


def fit_models(records, model):
    if model == "local-multipath":
        return [fits(x, y, np.arange(len(LAGS))) for x, y in records]
    if model == "local-echo":
        return [single_echo(x, y) for x, y in records]
    pooled_x = np.concatenate([x for x, _ in records])
    pooled_y = np.concatenate([y for _, y in records])
    if model == "direct":
        coeff = fits(pooled_x, pooled_y, [0])
    elif model == "shared-echo":
        coeff = single_echo(pooled_x, pooled_y)
    else:
        raise ValueError(model)
    return [coeff] * len(records)


def calibration(seed, secondary):
    return [broadband(seed, 1, cell, delay, secondary) for cell, (_, delay) in enumerate(CELLS)]


def waveform_mse(seed, model):
    errors = []
    for secondary in (0.0, SECONDARY):
        coefficients = fit_models(calibration(seed, secondary), model)
        for cell, (_, delay) in enumerate(CELLS):
            x, y = broadband(seed, 2, cell, delay, secondary)
            errors.append(np.mean((y - x @ coefficients[cell])**2))
    return float(np.mean(errors))


def tone(identity, phase):
    cycles = np.where(identity == 0, 2, 5)
    return np.sin(cycles[:, None] * WINDOW + phase[:, None])


def power(waves):
    return np.abs(waves @ FOURIER)**2


def decoder(seed):
    # Cross both identities exactly. Echo phase and the new delivered probe phase are independent.
    rng = rng_for(seed, 3)
    pairs = rng.permutation(np.tile(np.arange(4), 256))
    cue, probe = pairs // 2, pairs % 2
    echo = tone(cue, rng.uniform(0, 2*np.pi, len(cue)))
    signal = DIRECT * tone(probe, rng.uniform(0, 2*np.pi, len(probe))) + ECHO * echo
    features = power(signal + rng.normal(scale=NOISE, size=signal.shape))
    return np.stack([features[probe == k].mean(axis=0) for k in range(2)])


def accuracy(waves, centers, target):
    distances = ((power(waves)[:, None, :] - centers)**2).sum(axis=2)
    return float(np.mean(np.argmin(distances, axis=1) == target))


@dataclass
class ProbeBatch:
    expected: np.ndarray
    delivered_identity: np.ndarray
    blank: np.ndarray
    direct_probe: np.ndarray
    extra_tone: np.ndarray
    correction: np.ndarray


def probes(seed, cell, slot, coeff):
    reverse, delay = CELLS[cell]
    rng = rng_for(seed, 4, cell, slot)
    # Balanced cues and independently crossed, balanced delivered probes within each block.
    pairs = rng.permutation(np.tile(np.arange(4), 64))
    cue, identity = pairs // 2, pairs % 2
    n = len(cue)
    expected = cue ^ reverse
    inputs = np.zeros((n, slot + 1, SAMPLES))
    for order, which in enumerate((cue, 1-cue)):
        inputs[:, order] = tone(which, rng.uniform(0, 2*np.pi, n))
    inputs[:, 2:slot] = np.sin(3*WINDOW)
    blank = ECHO * inputs[:, slot-delay] if slot >= delay else np.zeros((n, SAMPLES))
    blank = blank + rng.normal(scale=NOISE, size=blank.shape)
    correction = np.zeros_like(blank)
    for lag, gain in zip(LAGS[1:], coeff[1:]):
        if slot >= lag:
            correction += gain * inputs[:, slot-lag]
    direct_probe = DIRECT * tone(identity, rng.uniform(0, 2*np.pi, n))
    # Injected by construction; the channel has no mechanism for learning this identity.
    extra_tone = ECHO * tone(expected, rng.uniform(0, 2*np.pi, n))
    return ProbeBatch(expected, identity, blank, direct_probe, extra_tone, correction)


def interval(values):
    """95% t interval over the 16 independently reseeded runs, conditional on this design."""
    values = np.array(values)
    assert len(values) == 16
    mean = float(values.mean())
    half = 2.13145 * float(values.std(ddof=1)) / np.sqrt(len(values))
    return {"mean": mean, "lower": mean-half, "upper": mean+half}


def confirmation(model):
    cells = {}
    for seed in CONFIRMATION:
        centers = decoder(seed)
        coefficients = fit_models(calibration(seed, 0.0), model)
        for cell, (reverse, delay) in enumerate(CELLS):
            for slot in SLOTS:
                batch = probes(seed, cell, slot, coefficients[cell])
                residual = batch.blank - batch.correction
                key = f"reverse={reverse},delay={delay},slot={slot}"
                cell_stats = cells.setdefault(key, {})
                conditions = (
                    ("raw", batch.blank, batch.expected),
                    ("corrected", residual, batch.expected),
                    ("delivered_corrected", residual+batch.direct_probe, batch.delivered_identity),
                    ("positive_corrected", residual+batch.extra_tone, batch.expected),
                )
                for name, waves, target in conditions:
                    cell_stats.setdefault(name, []).append(accuracy(waves, centers, target))
    return {
        "waveform_mse": {m: interval([waveform_mse(s, m) for s in CONFIRMATION]) for m in CANDIDATES},
        "omission": {k: {name: interval(vals) for name, vals in row.items()} for k, row in cells.items()},
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--model", choices=CANDIDATES, default=CANDIDATES[-1])
    outputs = parser.add_mutually_exclusive_group(required=True)
    outputs.add_argument("--score", action="store_true", help="development waveform MSE only")
    outputs.add_argument("--confirm", action="store_true", help="frozen confirmation design, all cells")
    args = parser.parse_args()
    if args.score:
        print(f"{np.mean([waveform_mse(s, args.model) for s in DEVELOPMENT]):.9f}")
    else:
        print(json.dumps(confirmation(args.model), indent=2))


if __name__ == "__main__":
    main()
