# A focused pulse still misses the transferred flux

We tested 270,816 positions, orientations and sizes for a resolved probe. None put 20% of its energy on strictly newly connected field lines on both deciding grids. At the most detailed quadrature the best common pulse put **0.296%** on its target at 48 × 60 × 64 and **0.011%** at 64 × 72 × 80. The study stopped at its predeclared instrument gate. No new twist-order trials ran. [Prospective protocol](protocol.md) · [Methods and reproduction](README.md)

![Measured pulse footprint, boundaries of the transferred flux and the energy fractions at four resolutions.](results/registration.svg)

| MHD grid | Original 225 writer lines reaching the receiver | Strictly transferred writer samples at the central height (out of 25,921) | Best common pulse energy on strictly transferred flux through its full thickness |
| --- | ---: | ---: | ---: |
| 24 × 36 × 40 | 72 | 1,536 | 2.210% |
| 32 × 48 × 56 | 60 | 1,104 | 1.417% |
| 48 × 60 × 64 | 53 | 113 | 0.296% |
| 64 × 72 × 80 | 48 | 0 | 0.011% |

Only the two new grids decide eligibility. The common packet on the older grids also exceeds the 5% limit on overlap with the original writer. All four grids gave zero of 225 endpoint arrivals before switching, in the independent sham, and with an off-path switch. The off-path states on the new grids use exact translation symmetry of the untwisted problem. On the old grids, independent off-path simulations match those translated magnetic fields within 1.3 × 10⁻¹³ code units.

## Why the instrument fails

Reconnection does reroute lines. On the finest grid, 6,003 of 25,921 densely sampled starting points in the writer ended in the receiver. Of these, 5,007 passed through a central-plane location that also connected to the same receiver before switching. Every one of those locations was previously connected to some part of the twisting vortices. A 16-start continuous search between sampled points found a best old footpoint still 0.0051 code units inside the original vortex boundary. It is a numerical search over the central plane. The finite packet also occupies layers above and below this plane, where a sliver of qualifying flux survives.

At 15 × 15 subcell sampling and half the original tracing step, the highest strict fraction of any single cell in any occupied layer was 11.6% and 12.0% on the two deciding grids. Even assigning all the perturbation energy to the best such cell falls short of 20% under this mesh representation. An independent energy-weighted sample hit the strict target on 75 of 24,000 rays and 3 of 24,000 rays, respectively. These are numerical integration checks on one configuration.

The selected pulse is centered at (0.36, 2.06, 4.13) with transverse radii 0.2403 and 0.3073 and a 60° rotation of the minor axis. The two grids put 4.88% and 3.93% on the original writer. Screening used 5 × 5 and 9 × 9 within-cell sampling. Of all candidates, 84,859 stayed below the 5% contamination cap across those checks. The finest central-plane strict area estimated by dense tracing was zero. The infinitesimal continuum limit remains unknown.

## What this changes

The apparent clean connection at the old source plane shrank with refinement. A new pulse aimed more precisely at that plane cannot answer the inheritance question in this setup. The initial broad-probe result still tests the spatially averaged +1% prediction. A local magnetic record remains undecided. A stronger experiment needs a switch geometry that produces a finite, resolution-stable area of genuinely new recipient flux before writing or probing any twist sequence. These calculations concern a model plasma and supply no observation of the Sun.

[Full numerical record](results/calibration.json) · [Source-plane cell measurements](results/source-cells.csv) · [Earlier broad-pulse experiment](../findings.md)
