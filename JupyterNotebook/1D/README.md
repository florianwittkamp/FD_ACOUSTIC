# 1D acoustic wave simulation in Jupyter

See the [setup instructions](../../README.md#quick-start) for Python 3.15 and dependencies. Run cells from top to bottom. Start the kernel in the notebook folder or repository root. The notebooks look for their own folder from the kernel working directory and its parents. If the notebook file cannot be located, they use the working directory.

Start with [FD_1D_DX4_DT2.ipynb](FD_1D_DX4_DT2.ipynb). The three pressure traces are saved in `Seismograms/`. The `_fast` versions use vectorized grid updates with the same model parameters.

## Compare accuracy

Run these five simulations before opening the comparison. Regenerate all five files after changing model parameters.

- [FD_1D_DX4_DT2_fast.ipynb](FD_1D_DX4_DT2_fast.ipynb)
- [FD_1D_DX4_DT3_ABS_fast.ipynb](FD_1D_DX4_DT3_ABS_fast.ipynb)
- [FD_1D_DX4_DT4_ABS_fast.ipynb](FD_1D_DX4_DT4_ABS_fast.ipynb)
- [FD_1D_DX4_DT4_LW_fast.ipynb](FD_1D_DX4_DT4_LW_fast.ipynb)
- [FD_1D_DX8_DT2_fast.ipynb](FD_1D_DX8_DT2_fast.ipynb)

Run [FD_1D_compare.ipynb](FD_1D_compare.ipynb) to overlay the receiver traces.
