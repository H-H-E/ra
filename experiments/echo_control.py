"""Negative control for missing-pulse decoding. Run with Python 3."""
import math
import random

SAMPLES_PER_SLOT = 40
TONE_FREQUENCIES = (2, 5)  # cycles per slot
DIRECT_GAIN = 0.7
ECHO_GAIN = 0.3
NOISE_SD = 0.55
PROBE_SLOT = 6  # zero-based, after two context tones and four common tones
SEED = 261129
TRAIN_COUNT = 600
TEST_COUNT = 1000


def tone(frequency, phase):
    return [
        math.sin(2 * math.pi * frequency * t / SAMPLES_PER_SLOT + phase)
        for t in range(SAMPLES_PER_SLOT)
    ]


def spectral_power(samples, frequency):
    scale = 2 * math.pi * frequency / SAMPLES_PER_SLOT
    real = sum(x * math.cos(scale * t) for t, x in enumerate(samples))
    imag = sum(x * math.sin(scale * t) for t, x in enumerate(samples))
    return (real**2 + imag**2) / SAMPLES_PER_SLOT**2


def trials(seed, count, omit):
    rng = random.Random(seed)
    labels = [i % 2 for i in range(count)]
    rng.shuffle(labels)
    common_pulse = tone(3, 0)
    for label in labels:
        # The two context tones have identical energy and occur in opposite orders.
        slots = [
            tone(TONE_FREQUENCIES[index], rng.uniform(0, 2 * math.pi))
            for index in (label, 1 - label)
        ]
        slots.extend([common_pulse] * 4)
        phase = rng.uniform(0, 2 * math.pi)
        probe = [0.0] * SAMPLES_PER_SLOT if omit else tone(TONE_FREQUENCIES[label], phase)
        slots.append(probe)
        drive = [sample for slot in slots for sample in slot]
        noise = [rng.gauss(0.0, NOISE_SD) for _ in drive]
        yield label, drive, noise


def receiver_features(drive, noise, slot, echo_gain, delay_slots):
    start = slot * SAMPLES_PER_SLOT
    delay = delay_slots * SAMPLES_PER_SLOT
    received = []
    for t in range(start, start + SAMPLES_PER_SLOT):
        delayed = drive[t - delay] if t >= delay else 0.0
        received.append(DIRECT_GAIN * drive[t] + echo_gain * delayed + noise[t])
    return tuple(spectral_power(received, freq) for freq in TONE_FREQUENCIES)


def fit_centers(training, echo_gain, delay_slots):
    groups = [[], []]
    for label, drive, noise in training:
        groups[label].append(receiver_features(drive, noise, PROBE_SLOT, echo_gain, delay_slots))
    return [tuple(sum(column) / len(group) for column in zip(*group)) for group in groups]


def count_correct(test, centers, slot, echo_gain, delay_slots):
    correct = 0
    for label, drive, noise in test:
        features = receiver_features(drive, noise, slot, echo_gain, delay_slots)
        distances = [sum((a - b)**2 for a, b in zip(features, center)) for center in centers]
        prediction = distances.index(min(distances))
        correct += prediction == label
    return correct


def main():
    training = list(trials(SEED, TRAIN_COUNT, omit=False))
    delivered = list(trials(SEED + 1, TEST_COUNT, omit=False))
    omitted = list(trials(SEED + 2, TEST_COUNT, omit=True))
    print("Correct classifications out of 1000 balanced trials per condition")
    for gain in (ECHO_GAIN, 0.0):
        centers = fit_centers(training, gain, delay_slots=6)
        for name, data, slot in (
            ("delivered", delivered, PROBE_SLOT),
            ("omitted", omitted, PROBE_SLOT),
            ("before omission", omitted, PROBE_SLOT - 1),
        ):
            hits = count_correct(data, centers, slot, gain, delay_slots=6)
            print(f"echo gain {gain:.1f} | {name:<15} | {hits}")

    # Keep the trained decoder, test inputs, trial noise, and scoring time fixed.
    # Change only the path length. At five slots, the other context tone returns.
    centers = fit_centers(training, ECHO_GAIN, delay_slots=6)
    for delay_slots in (5, 6, 7):
        hits = count_correct(omitted, centers, PROBE_SLOT, ECHO_GAIN, delay_slots)
        print(f"delay {delay_slots} slots | omitted         | {hits}")


if __name__ == "__main__":
    main()
