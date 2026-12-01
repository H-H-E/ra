# A pulse in a newly connected coronal leg

This experiment writes two twists at one wall of a simulated plasma, changes a bundle's magnetic connection, then reads an upper slab with a pulse generated entirely inside it. The setup is a Cartesian current-sheet model with a guide field. It is small enough to reproduce on a multicore CPU. All distances, times, work and energies are in dimensionless code units.

## Reproduction

Use a C++ compiler, Make, Git, Python 3, NumPy 2, SciPy and Matplotlib. Run these commands from the Ra root. The experiment uses one Athena++ process per assignment, with independent assignments concurrent. Set the job count to fit the machine.

```sh
git clone https://github.com/PrincetonUniversity/athena.git ../ra-athena
git -C ../ra-athena checkout 1395e2f543f4368d448cb1a2cf92ba1f910e3416
cp experiments/recipient_mhd/ra_memory.cpp ../ra-athena/src/pgen/
(cd ../ra-athena && python3 configure.py --prob=ra_memory -b --flux=hlld && make -j6)
export ATHENA_BIN="$(cd ../ra-athena && pwd)/bin/athena"
export OPENBLAS_NUM_THREADS=1
export PYTHONDONTWRITEBYTECODE=1
study="$(pwd)/experiments/recipient_mhd"
runs="$(pwd)/../ra-mhd-runs"
mkdir -p "$runs"
python3 "$study/suite.py" "$runs" base fine narrow broad holdout1 holdout2 holdout3 holdout4 holdout5 holdout6 --jobs 7
python3 "$study/analyze.py" "$runs" base fine narrow broad holdout1 holdout2 holdout3 holdout4 holdout5 holdout6 --jobs 3
python3 "$study/rays.py" "$runs"
python3 "$study/diagnostics.py" "$runs" controls
python3 "$study/diagnostics.py" "$runs" writer
python3 "$study/registration.py" "$runs"
python3 "$study/tagged_lines.py" "$runs"
python3 "$study/summarize.py" "$runs" "$study/results"
python3 "$study/plot_results.py"
```

Run in a fresh output directory to reproduce from scratch. The suite can resume from completed cases. The analysis, field-line and tagged-line scripts can run alongside the suite. The tagged-line analysis also needs the separate no-write calibration. The primary case measurements and the quantities derived from them are retained in the repository. Regenerate full field checkpoints using the commands above.

## Physics

The initial field is $B_x=0$, $B_y=0.8\tanh[\sin(\pi x/2)/w]$, $B_z=1$. Density is one and the initial pressure is $0.65-B_y^2/2$, so the continuous total pressure is uniform. The box is 4 by 6 by 6. Periodicity is imposed across x and y. The two z walls impose line tying through reflected primitive velocities. Two offset compact vortices act on the lower wall over successive intervals of length 1.4. Motion ceases before the switch. At fixed write history the on-path, off-path and sham arms have the same driving and measured boundary work. The work itself depends on the signs and order of driving a prestressed field.

Athena++ evolves adiabatic compressible magnetohydrodynamics with constrained transport, the HLLD Riemann solver, a second-order van Leer integrator and spatially localized Ohmic resistivity. The resistive patch is active from time 3.5 to 6.5, centered at z = 2, with compact support ending at z = 3.15. The control patch is displaced by half a y period. The ideal sham has zero explicitly imposed resistivity and still experiences numerical diffusion. After the switch all arms receive the same momentum drag, with the lost kinetic energy removed, to define a reproducible relaxation regime. The artificial drag and coarse resolution limit solar extrapolation. [Athena++ solver paper](https://doi.org/10.3847/1538-4365/ab929b)

At time 15, conserved variables and all three staggered face fields are copied into the isolated upper slab. The discretization of magnetic divergence survives the crop. The two replay runs have identical boundaries, zero resistivity and zero drag. One receives a compact transverse perturbation created by the discrete curl of an edge potential and an opposing velocity kick. Density and gas pressure are preserved. The other supplies the background. The detector integrates the outgoing transverse Elsässer energy flux estimated from differences of the paired fields. This measures the outgoing Alfvén-polarized component of the disturbance. The probe's duration and location, the statistic, and the failure criteria were fixed in the [protocol](protocol.md).

The field-line count uses a uniform area sample at the writer. A second fraction weights each sample by the initial point's normal field in the traced snapshot. Samples within a field map are correlated. Uncertainty in the main comparison comes from the six independently drawn sheet and switch geometries. Each geometry contributes one paired contrast.
