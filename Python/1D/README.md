# 1D acoustic wave simulation in Python

See the [setup instructions](../../README.md#quick-start) for Python 3.15 and dependencies. The scripts resolve paths relative to their own location.

Start with [FD_1D_DX4_DT2.py](FD_1D_DX4_DT2.py). The three pressure traces are saved in `Seismograms/`. The `_fast` versions use vectorized grid updates with the same model parameters.

## Compare accuracy

Run these five simulations before opening the comparison. Regenerate all five files after changing model parameters.

- [FD_1D_DX4_DT2_fast.py](FD_1D_DX4_DT2_fast.py)
- [FD_1D_DX4_DT3_ABS_fast.py](FD_1D_DX4_DT3_ABS_fast.py)
- [FD_1D_DX4_DT4_ABS_fast.py](FD_1D_DX4_DT4_ABS_fast.py)
- [FD_1D_DX4_DT4_LW_fast.py](FD_1D_DX4_DT4_LW_fast.py)
- [FD_1D_DX8_DT2_fast.py](FD_1D_DX8_DT2_fast.py)

Run [FD_1D_compare.py](FD_1D_compare.py) to overlay the receiver traces.

[FD_1D_dissipation_dispersion.py](FD_1D_dissipation_dispersion.py) runs independently. It plots the remaining amplitude after 2,000 steps and the relative phase speed error for 15 grid points per wavelength. As in the MATLAB example, curves stop at each method’s stability limit.
