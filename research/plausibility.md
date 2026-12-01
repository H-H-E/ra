# Where the Sun could keep a record of its past

**My first bet is on magnetic memory.** Two regions can receive the same total driving yet end up connected differently because the motions occurred in a different order. An identical later pulse can then take a different route. This gives Ra a candidate storage medium, a way to read it, and an experiment that could locate where the information goes. Existing solar evidence supports the ingredients. Whether a newly connected region can recover the old pulse order remains open.

| Ra proposal | What is physically plausible | What would change the assessment |
| --- | --- | --- |
| **1st. Which piece inherits the past?** (repo hypothesis 2) | Magnetic field geometry and stress are concrete carriers. High-cadence IRIS images show slipping flare kernels interpreted as changing magnetic connectivity. Theory shows how reconnection can redistribute field-line helicity. Neither finding measured inheritance of a cue. | Identify an earlier pulse order at a *new* receiver after transient waves decay. Switch its magnetic connection independently of the history. Localize the carrier by a state intervention. [IRIS observations](https://doi.org/10.1038/s41550-024-02396-4) · [Field-line helicity calculation](https://arxiv.org/abs/1501.04856) |
| **2nd. Two kinds of silence** (repo hypothesis 1) | A delayed wave can carry an earlier tone into a silent interval. Solar fan-loop observations show common amplitude modulations along the propagation path. A learned cue-to-ending association would require an additional mechanism that can change with exposure. | Randomize changes of the association independently of path, input spectrum, and observing window. Look for a change that accumulates with exposure and survives calibration of a changing channel. [Sunspot wave observations](https://doi.org/10.1088/2041-8205/812/1/L15) |
| **3rd. Can a loop recognize its own echo?** (repo hypothesis 3) | A previous pulse can alter the conditions encountered by the next one. Coronal cooling leaves observable time lags, and waves undergo frequency-dependent damping. An origin-specific response adds a harder requirement: a separate signal from the launching site must influence the returning wave. | Deliver the same wave from either origin. Interrupt the proposed advance signal while preserving the receiver's temperature, density, phase and incoming waveform as closely as the model permits. A difference attributable to measured state already has a physical explanation. [Cooling in an active region](https://doi.org/10.1088/0004-637X/753/1/35) · [Coronal wave damping](https://doi.org/10.1088/2041-8205/718/2/L102) |

## A passive echo passed the reversal test

I reproduced all nine counts in the original benchmark, including 900 correct identifications among 1,000 omissions. Its echo returned the first of two earlier tones. An ideal larger-spectral-power decoder gives an independent check. For two orthogonal tones, random phase, Gaussian sample noise with standard deviation $s$, echo amplitude $a$, and $N$ samples, its probability of choosing the echoed tone is $1-\tfrac12\exp[-Na^2/(8s^2)]$. The empty frequency bin has exponential power; averaging its tail probability over the signal bin gives this expression. At the repo settings ($N=40$, $a=0.3$, $s=0.55$) it gives **88.7%**. The repo uses estimated centroids, so exact agreement is unnecessary.

The new experiment asked a harder question. Could the receiver appear to adopt the opposite cue-to-tone association? I shortened the path delay from six slots to five when the association flipped. That brought the *second* context tone into the scoring window. The delay change was imposed externally. The channel never received an association label or updated itself from examples.

| Rule for which tone was due | Echo delay | Raw omission accuracy | After removing the calibrated echo |
| --- | ---: | ---: | ---: |
| Original | 6 slots | 87.4% (86.6–88.2) | 50.6% (49.5–51.8) |
| Reversed | 5 slots | 86.4% (84.7–88.1) | 49.7% (48.0–51.3) |
| Original | 5 slots | 13.2% (12.1–14.2) | 48.0% (46.2–49.9) |
| Reversed | 6 slots | 12.4% (11.2–13.6) | 49.7% (48.1–51.3) |

Each cell contains 4,096 omissions across 16 independently seeded reruns. Parentheses give 95% t intervals across runs, conditional on the chosen simulator. Each run used a frozen tone decoder trained on delivered examples with cue and actual ending independently balanced. Across the four primary conditions, the corrected decoder retained **99.98%** accuracy on delivered probes and **86.94%** on a weak tone deliberately inserted at the receiver during silence. The latter checks sensitivity to a residual signal. It supplies no learning mechanism.

Timing gave another diagnostic. With the original rule and a six-slot delay, raw accuracy was 49.2%, 87.4%, and 13.5% when scoring slots five, six, and seven, respectively. The apparent prediction followed the arrivals of the two earlier tones. The [full output](../autoresearch/loop-261130-1749/confirmation.json) includes all timing and crossed conditions.

![In four conditions the raw tone score tracks the echo delay while corrected scores cluster near chance. A separate map shows how the same pair of twists produces different endpoints when reversed.](physical-controls.svg)

In the left panel the whiskers show between-run uncertainty. In the right panel the color at each starting point gives the distance between its two possible final endpoints. White crosses mark the centers of twisting.

### What Autoresearch optimized

The selection metric was prediction error on fresh broadband waveforms. Separate noise drives calibrated the response. Omitted-tone labels never entered model selection. Three predeclared iterations each improved development error, and their ordering held on fresh seeds. The injected noise has variance 0.3025, giving a reference floor in expectation.

| Model | Development mean squared error | Confirmation mean squared error |
| --- | ---: | ---: |
| Direct path | 0.39775 | 0.39891 |
| One reflected path shared across blocks | 0.36447 | 0.36550 |
| One reflected path calibrated per block | 0.30808 | 0.30912 |
| Multiple reflected paths calibrated per block | 0.30126 | 0.30234 |

All prespecified thresholds passed. The candidate lag grid included the actual delays, calibration was available inside each stationary block, and the generator was linear. A telescope offers no such guarantee. The result is an existence proof for a confound in a two-block design. It says nothing about how frequently solar paths shift in step with a chosen cue rule. The full hypothesis's exposure curve, independently randomized reversals and nonlinear competitors remain live tests. [Protocol recorded before evaluation](2026-11-30-protocol.md) · [Iteration log](../autoresearch/loop-261130-1749/results.tsv)

## A specific carrier for pulse order

In a second calculation, I started with a straight field anchored at one end and imposed two localized, opposite rotations on its other boundary. Both histories received exactly the same two imposed velocity fields for the same durations. Changing their order changed which endpoint belonged to a given starting point. The construction uses ideal transport and prescribed motions, following the logic of localized twist maps in coronal braiding models. Equality of the driving pulses does not guarantee equality of the resulting magnetic energies. [Coronal braid models](https://doi.org/10.1088/0004-637X/704/2/1288)

The peak rotation was 1.25 radians per twist. The width was one model length unit. Over a four-width square, the RMS difference in endpoints for centers one width apart was **0.361753 widths** on a 320 × 320 grid. The 80 × 80 result was 0.361757. With coincident centers, the rotations canceled to machine precision. An independent Runge–Kutta integration of the velocity field matched the analytic endpoints to within $1.1\times10^{-10}$ widths on a separate grid. This establishes order storage in the constructed field-line map. The calculation ends before relaxation or reconnection and contains no emission model or new receiver.

## The experiment I would fund

The connected-probe experiment below tests whether the information reaches a new region. The [revised magnetic-memory hypothesis](hypotheses.md#2-which-piece-inherits-the-past) adds a local probe after causal isolation to distinguish retention in the recipient from continued access to the writer.

Use a resistive magnetohydrodynamic model with an identifiable A–B connection and a potential new receiver C. Apply equal-duration, energy-matched pulse sequences to B in opposite orders. Record the *realized* magnetic and thermal energies. Wait until measured residual wave power in a no-probe control falls beneath a threshold fixed from a pilot. Randomly assign either an A–B to A–C switch or a sham. Then deliver the same small probe at A. Pair each run with an otherwise identical no-probe run so the outcome is C's incremental response to the probe.

Freeze the receiver window and the definition of connectivity using independent field tracing. Hold out whole geometries, including unseen separations and resistivities. Score the difference in balanced order-decoding accuracy between switched and sham runs. Estimate uncertainty over independently generated geometries. A positive result needs an identifiable carrier: for example, exchange admissible, divergence-free magnetic states between matched simulations while controlling boundary flux, and test whether the readout follows the exchanged state. Run a thermal-state control as well. A trace carried entirely by stress in the shared region A would establish local physical memory transported through a new connection. Evidence for storage spread across the old group would require the group's joint state to improve predictions beyond A alone.

The 25 September 2022 confined flare observed by IRIS at roughly two-second cadence supplies a real geometry and an observational benchmark for the switch. Its public images can constrain the synthetic observing conditions. A single natural flare provides neither the counterfactual pulse order nor a matched sham. The accompanying 3-D simulation outputs are listed as available upon request. [Observing campaign and data availability](https://doi.org/10.1038/s41550-024-02396-4)

## What this implies for consciousness

For a measurement to update the odds of stellar experience, two accounts with different commitments about experience need to predict different measurements. An experiencing Sun and a Sun without experience could both have exactly the magnetic storage and wave propagation demonstrated here. Human perturbational-complexity work had an independent calibration population whose members could report whether they experienced anything. Ra has no stellar equivalent. A successful transfer result would establish a mechanism for storing and retrieving information. A further theory would need to explain which causal organization matters for experience and make a new, risky prediction on that basis. [Human PCI validation](https://doi.org/10.1002/ana.24779) · [Preregistered comparison of consciousness theories](https://doi.org/10.1038/s41586-025-08888-1)

## Reproduce

Python 3 and NumPy run the numerical experiments. Matplotlib is required only to regenerate the figure. The tested Autoresearch package is Udit Goenka's Codex distribution at release v2.3.01, upstream commit `e3504cd`. The repository copy includes the MIT license and puts the upstream version in Codex-compatible metadata. [Upstream release](https://github.com/uditgoenka/autoresearch/releases/tag/v2.3.01)

```sh
python3 experiments/echo_control.py
python3 experiments/omission_benchmark.py --score
python3 experiments/omission_benchmark.py --confirm
python3 experiments/footpoint_order.py
python3 experiments/plot_plausibility.py
```
