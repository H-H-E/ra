# A passive echo can identify a pulse that never arrived

**Result from a synthetic negative control.** A decoder correctly classified the identity of an omitted pulse in 900 of 1,000 balanced trials using the output of a fixed two-path channel. Shortening the echo delay by one slot flipped which tone arrived at the receiver and lowered accuracy to 103 of 1,000. The channel had a delay line, additive readout noise, and fixed gains. It had no learning rule. These numbers demonstrate a possible failure of the test; they estimate nothing about solar data.

## Construction

The driving sequence starts with two equal-energy tones, A and B, in either order. Four identical pulses follow. On delivered trials, the probe is a new tone at the frequency of the first context tone, with an independent random phase. On omission trials, the source emits zero throughout the probe slot. Contexts have identical energy and frequency counts. The relation between the old cue and delivered probe is deliberate: any stored trace of the cue can masquerade as information about the expected probe.

The receiver records `y[t] = 0.7 x[t] + g x[t − d] + noise[t]`. Each slot contains 40 samples, A and B have two and five cycles per slot, and independent Gaussian readout noise has standard deviation 0.55. At the reference delay of six slots, the first tone arrives again exactly during the silent probe window. The second context tone arrives at that time if the delay is shortened to five slots. At seven slots the echo in the scoring window would originate before the trial began, when the input was zero.

A nearest-centroid decoder uses only the spectral powers at the two tone frequencies in the receiver window. It trains on 600 delivered trials and sees 1,000 fresh delivered trials and 1,000 fresh omission trials, balanced by context. Train, delivered-test and omission-test seeds are 261129, 261130 and 261131. For the gain comparison, each gain has its own decoder trained on delivered trials. For the delay comparison we freeze the decoder trained at six slots, the test drive, readout noise, labels and scoring window.

| Correct out of 1,000 | Delivered pulse | Missing pulse | Window just before omission |
| --- | ---: | ---: | ---: |
| Reference echo, gain 0.3 | 993 | 900 | 493 |
| Echo disabled | 1,000 | 494 | 488 |

| Echo delay with the decoder held fixed | Missing pulse classified correctly |
| --- | ---: |
| Five slots | 103 / 1,000 |
| Six slots | 900 / 1,000 |
| Seven slots | 500 / 1,000 |

## Consequence for the hypothesis

Cross-validation, matched recent inputs, equal total energy and even a chance-level pre-omission check all coexist with 90% omission accuracy. The channel does carry information: an earlier pulse travels the long way around. The false inference would be attributing that information to an expectation about the missing pulse. The echo delay was chosen on purpose to construct this counterexample.

For the next experiment, estimate the channel's impulse response on separate trials, vary the expected pulse time independently of path length, and reverse which ending usually follows each cue. Independently cross cue and delivered identity on decoder-training probes. A fixed echo should follow its path delay and original cue identity. A reproducible change that follows the newly established association would justify testing what physical state adapted. Even that result would leave subjective experience unresolved.

## Reproduce

From the repository root run `python3 experiments/echo_control.py`. The script uses the Python standard library. The two tables above are the output counts from the committed experiment.
