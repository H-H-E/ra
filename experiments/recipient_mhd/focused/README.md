# Reproduce the focused probe calibration

Use the [pinned Athena++ build](../README.md) with its custom problem generator. Start in the repository root. The earlier study's no-write output directory supplies the six original baseline checkpoints (pre and post states for both grids and their controls). To generate them independently, run the earlier study's `diagnostics.py <old-runs> controls` with an existing output directory. The new study needs a C++17 compiler on PATH, Python, NumPy, SciPy and Matplotlib. Every calculation below uses untwisted states.

```sh
export OPENBLAS_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1
export ATHENA_BIN="$(cd ../ra-athena && pwd)/bin/athena"
focus="$(pwd)/experiments/recipient_mhd/focused"
runs="$(pwd)/../ra-focused-runs"
oldruns="$(pwd)/../ra-mhd-runs"
mkdir -p "$runs"
python "$focus/calibrate.py" "$runs" --jobs 2
for grid in base fine refined finest; do
    python "$focus/maps.py" "$runs" "$oldruns" "$grid" 9
    python "$focus/maps.py" "$runs" "$oldruns" "$grid" 15 --step .02
    python "$focus/writer_audit.py" "$runs" "$oldruns" "$grid"
    python "$focus/margin.py" "$runs" "$oldruns" "$grid"
done
for grid in refined finest; do
    python "$focus/maps.py" "$runs" "$oldruns" "$grid" 5
done
python "$focus/search.py" "$runs"
for grid in refined finest; do
    python "$focus/validate.py" "$runs" "$grid"
done
python "$focus/controls.py" "$runs" "$oldruns"
python "$focus/collect.py" "$runs" "$runs/published"
python "$focus/figure.py" "$runs" "$runs/published/registration.svg"
```

`maps.py` traces full-volume checkpoints with the same periodic trilinear RK4 field interpolation as the first study. It checks a random selection of endpoints against the earlier SciPy implementation. Horizontal subcell sampling assumes uniform perturbation energy within each MHD cell. The vertical sum uses native mesh layers and the energy of the discrete curl. The energy statistic is the initial packet energy. It measures launch coverage and does not require evolving a wave.

`search.py` evaluates every accepted shape, location and angle with full-volume energy weights. A second implementation in `validate.py` computes the discrete weights directly in NumPy and checks 24,000 independent energy-weighted ray draws per deciding grid with SciPy. The writer-side audit traces uniformly spaced footpoints forward and tests eligibility from the same source height. The boundary optimizer checks for thin feasible islands between footpoints. It returns the best point found in 16 local optimizations.

The control with a translated resistive patch can be reconstructed exactly up to rounding from a half-period y translation of a zero-twist solution. The original grids have separate runs to check this symmetry. Each new grid has an independently evolved zero-resistivity sham. The two new grids constitute resolution checks of one physical configuration.
