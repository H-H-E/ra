# Did a newly connected region retain the order of two twists?

**The broad probe missed the predicted effect in this 3-D plasma model.** The magnetic switch redirected field lines into the receiving patch, and a known field tilt shifted the detector. The signed switch-minus-sham effect across six held-out geometries was **-0.029% (95% interval -0.186% to 0.128%)**, below the predeclared +1% of injected probe energy. The baseline effect changed sign on a finer grid. The output measures a directional pulse-energy difference.

There is a substantial limit to that negative result. Independent tracing estimated that only 0.89% and 0.48% of the primary packet's energy sampled the specific flux that met the transfer criterion on the two grids. The experiment tested a spatially averaged readout well. Its sensitivity to a record confined to a narrow magnetic bundle remains unresolved.

![Flux reaching the receiving patch and the measured signed effects on two grids and eight additional parameter configurations.](results/recipient-test.svg)

## What actually ran

We used a pinned version of Athena++ to evolve the full three-dimensional, adiabatic, compressible, resistive magnetohydrodynamic equations with constrained transport. Each geometry received two orderings of the same twists, all four pairs of twist directions, and three switch assignments. The on-path pulse of resistivity acted on the writer's flux, the off-path pulse acted elsewhere with the same prescription, and the sham used zero explicit resistivity. We ran **240 signed write-and-transfer simulations** across ten configurations, including a second resolution of the baseline. Each configuration supplied exactly one primary contrast. The finer baseline is a numerical check. [Prospective protocol](protocol.md) · [Solver source and reproduction](README.md) · [Athena++ methods](https://doi.org/10.3847/1538-4365/ab929b)

We took a checkpoint after the transients subsided and discarded the writer and the resistive layer. We then launched and measured a weak pulse inside the retained slab. Each pulse had its own no-probe replay for background subtraction. The same measurement was made before switching to check leakage, for a total of **960 replay simulations**, or 480 pulse/background pairs (two stages × 240 histories). The independently drawn geometries varied sheet width, switch position and resistivity within the bounds fixed before inspection of signed outcomes. The interval is a two-sided t interval on six paired geometry contrasts. It does not cover discretization error, other coronal regimes or observational noise.

## Primary results

All scores below are percentages of injected probe energy. A positive switch-minus-sham value of at least 1% was the prespecified target. The flux column reports the range of unweighted writer-seed fractions. The figure and case data also give normal-flux weighting. The failure count applies to the numerical connectivity, quietness and time-of-flight gates taken together.

| Configuration | Writer seeds reaching C after the switch | Switch minus sham | Switch minus off-path | Gated cases failing (of 24) |
| --- | ---: | ---: | ---: | ---: |
| base | 31.6–33.3% | -0.030% | 0.157% | 0 |
| fine | 26.7–28.4% | 0.075% | 0.008% | 0 |
| narrow | 32.4–33.8% | 0.009% | 0.294% | 0 |
| broad | 32.0–33.8% | 0.196% | 0.044% | 0 |
| holdout1 | 30.2–31.6% | -0.104% | 0.108% | 0 |
| holdout2 | 32.4–33.8% | -0.028% | 0.041% | 0 |
| holdout3 | 32.0–33.8% | -0.081% | 0.215% | 0 |
| holdout4 | 32.9–33.3% | -0.007% | 0.051% | 0 |
| holdout5 | 33.3–35.1% | -0.198% | 0.260% | 0 |
| holdout6 | 29.8–31.6% | 0.244% | 0.092% | 0 |

Across the independent geometries, the switch-minus-off-path contrast was 0.128% (95% interval 0.034% to 0.222%). All 240 cases passed the prespecified connectivity, quietness and time-of-flight checks. An independent calculation reproduced the six primary contrasts and their interval. A fresh end-to-end repeat of one signed on-path case reproduced both checkpoints and its metrics byte for byte. The largest discrete magnetic divergence was 2e-13 in code units. Halving the field-tracing step changed the sampled connectivity fraction by at most 0.444 percentage points. A zero explicit resistivity in the sham still allows finite-resolution diffusion.

## Was there a write, a switch, and a working detector?

* **Write.** Before switching, reversing the twists changed the field-line map inside the writer. For the signed order interaction, the RMS displacements at z = 1 were 0.00498 and 0.00605 length units. These are calculations on the evolved fields. The spread of measurements across different lines from one run supplies no independent sample size.
* **Switch.** Both baseline grids routed writer flux into the fixed far-wall patch. The fraction reaching it before switching or in the two baseline controls was zero. Within each history the three assignments had identical pre-switch driving. In the baseline, integrated Ohmic heating estimates for on- and off-path cases ranged from 1.334 to 1.345 energy units. Work exchanged with the prestressed field varied with twist order and direction. Full per-run work and heating estimates are included.
* **Read.** Changing the sign of an imposed test tilt produced a positive detector separation of 3.75% and 8.18% on the coarse and finer grids. Halving probe amplitude and changing the distance to the lower replay boundary shifted nominal, no-write scores by up to 0.103% and 0.043%. Tiny primary contrasts must be interpreted against these numerical checks. The smallest estimated boundary arrival time across post-switch replays was 0.729 versus a read window ending at 0.700. The bound uses the maximum fluid speed plus an upper bound on fast-wave speed across the mesh and sampled time steps.

## Where the probe actually landed

Reaching the correct patch on the far wall and illuminating the transferred flux inside the volume are different requirements. In no-write calibrations, we traced the energy-weighted source footprint in both directions before and after switching. The strict target comprises points that belonged to the receiver patch before and after, lay outside the *entire* original vortex support, and ended connected to the small writer core. We projected the finite pulse onto its central source plane and repeated the footprint integral at up to 9 × 9 samples per cell. This estimates overlap on interpolated field maps. It cannot resolve structures absent from the MHD grid.

On the coarse and finer grids, respectively, 5.9% and 4.9% of the pulse sampled the final writer core. Requiring all four conditions reduces these to the sub-percent fractions above. The prespecified secondary placement search found no packet meeting its 20% criterion on both center-sampled grids. We therefore did not run a second wave test at a selected location.

An additional magnetic-only check read field-line displacements in the uppermost 0.55 length units. Its starting points were chosen using only no-write simulations. Of 1,275 fixed wall points, 12 met the strict criterion on both grids. On these common points in the finer baseline, the RMS order displacement was 0.003438 length units for switch minus sham and 0.003415 for off-path minus sham. Differencing switch and off-path directly left 0.000052. The local field contained an order-sensitive pattern, but the translated control reproduced nearly all of this baseline pattern. These point traces do not propagate a finite-width pulse. The fixed tagged points can also change membership under the signed writes.

## Interpretation

Reject the proposed **+1% average shift for this broad probe in the sampled slab family** to the precision of the held-out comparison. There is no reproducible positive transfer-specific shift at the claimed scale on the two baseline grids. A small order-dependent effect, a different retention time, and information confined to much narrower flux remain possible. The all-sign contrast also leaves other potential codes untested. This experiment used artificial drag and localized resistivity in a coarse sheared slab. It supplies no observation about subjective experience or actual solar emissions.

For a stronger test, first demonstrate on no-write runs that a resolved pulse carries a substantial fraction of its energy on the transferred bundle at two converged resolutions. Increase the width of the independently tagged writer flux or refine around its mapped cross-section. Then freeze the probe there before collecting signed trials. A pass would justify the substantially harder force-balanced magnetic-versus-thermal state exchange. With the present coverage, swapping states could identify what shifted the broad beam while saying little about the newly connected flux.

[240 case measurements](results/cases.csv) · [Contrasts and intervals](results/summary.json) · [Sensitivity, registration, writer and tagged-line checks](results/diagnostics.json)
