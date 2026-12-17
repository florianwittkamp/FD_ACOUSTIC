# Finite-difference seismic wave simulation

This is a collection of **Matlab** and **Python** scripts for simulating **seismic wave propagation** in 1-D and 2-D. The wave propagation is based on the first-order acoustic wave equation in stress-velocity formulation (e.g., *Virieux (1986)*), which is solved by Finite-Differences on a staggered grid.

![A 5 Hz pulse spreads from a point source and reflects at the grid edges. Three pressure traces show successive arrivals.](docs/wavefield.gif)

The [2D notebook](JupyterNotebook/2D/FD_2D_DX4_DT2_fast.ipynb) produced the pressure field above. Cyan and orange show opposite polarities on a compressed amplitude scale. The three white markers lie 300, 450 and 600 m from the source. The traces share a linear scale. The grid edges reflect waves.

## Contents

This repository contains 1-D and 2-D versions of Finite-Difference wave simulation codes in both Matlab and Python. The source code can be found in the `Matlab/`, `Python/`, and `JupyterNotebook` directories, respectively.

Higher spatial orders are achieved through a classical Taylor expansion.

For higher temporal orders, two methods are available:

1. Lax–Wendroff method (only in 1-D). Theory: *Dablain (1986)*
2. Adams-Bashforth method. Theory: *Bohlen & Wittkamp (2016)*

To explore the influence of different orders of accuracy, you can run the script `FD_1D_compare` or `FD_2D_compare`.

Additionally, in 1-D, scripts are provided for calculating and plotting numerical dispersion, as well as numerical dissipation (Adams-Bashforth method). These scripts are available in [Matlab](Matlab/1D/FD_1D_dissipation_dispersion.m) and [Python](Python/1D/FD_1D_dissipation_dispersion.py). The underlying theory is presented in *Bohlen & Wittkamp (2016)*.

## Quick start

Run these commands from the repository root in a Python virtual environment.

```sh
python -m pip install -r requirements.txt
python Python/1D/FD_1D_DX4_DT2_fast.py
python Python/1D/FD_1D_dissipation_dispersion.py
```

The Python scripts use NumPy and Matplotlib. The reference environment is Python 3.15.2, NumPy 2.5.5 and Matplotlib 3.11.2. The requirements allow newer versions. For interactive notebooks, install JupyterLab separately in the same environment.

```sh
python -m pip install jupyterlab
python -m jupyterlab JupyterNotebook
```

| Example | Python | Jupyter | MATLAB / GNU Octave |
| --- | --- | --- | --- |
| 1D wave propagation and comparison | [Scripts](Python/1D/) | [Notebooks](JupyterNotebook/1D/) | [Comparison](Matlab/1D/FD_1D_compare.m) |
| 2D wave propagation | [Script](Python/2D/) | [Notebooks](JupyterNotebook/2D/) | [Comparison](Matlab/2D/FD_2D_compare.m) |

## MATLAB and GNU Octave

From the repository root, run `run('Matlab/1D/FD_1D_compare.m')` or `run('Matlab/2D/FD_2D_compare.m')`. Each comparison runs the simulations first. The nested loops can take several minutes or longer in Octave.

The 1D dissipation and dispersion examples compare temporal orders 2, 3 and 4 at spatial order 8. The .m script requires MATLAB's Symbolic Math Toolbox or the Octave symbolic package. In Octave, run `pkg load symbolic` before `run('Matlab/1D/FD_1D_dissipation_dispersion.m')`. The reference Octave environment used GNU Octave 9.4.0 and symbolic 3.2.1. The updated scripts were checked on reduced grids in Octave. Native MATLAB verification is pending.

## Comparing results

Each simulation writes three pressure traces to the adjacent `Seismograms/` directory. Python scripts and notebooks use separate directories and save NumPy arrays. MATLAB and Octave use `.mat` files. Rerun simulations before comparing results from older checkouts.

| Default | 1D | 2D |
| --- | --- | --- |
| Grid | 2,000 points at 2.5 m | 200 × 200 points at 15 m |
| Wave speed | 1,000 then 1,500 m/s | 3,000 m/s |
| Density | 1 then 1.5 g/cm³ | 2.2 g/cm³ |
| Ricker source | 10 Hz at 250 m | 5 Hz at (1,500 m, 1,500 m) |
| Receivers | 1,000, 2,000 and 4,500 m | 300, 450 and 600 m below the source |
| Duration | 10 s | 1 s |

Both models use a unit source amplitude and a Courant number of 0.5. MATLAB indices start at one, so the same physical grid point has an index one higher than in Python. In particular, the second MATLAB 2D trace now records pressure instead of vertical particle velocity.

## Literature

* *Bohlen, T., & Wittkamp, F.* (2016). Three-dimensional viscoelastic time-domain finite-difference seismic modeling using the staggered Adams–Bashforth time integrator. Geophysical Journal International, 204(3), 1781-1788 (https://doi.org/10.1093/gji/ggv546).

* *Dablain, M. A.* (1986). The application of high-order differencing to the scalar wave equation. Geophysics, 51(1), 54-66 (https://doi.org/10.1190/1.1442040).

* *Virieux, J.* (1986). P-SV wave propagation in heterogeneous media: Velocity-stress finite-difference method. Geophysics, 51(4), 889-901 (https://doi.org/10.1190/1.1442147).


## Licence

This collection is available under the GNU General Public License v3.0. See the [LICENSE](LICENSE) file for more information.
