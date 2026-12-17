"""Numerical dissipation and dispersion after Bohlen & Wittkamp (2016).

Python counterpart of Matlab/1D/FD_1D_dissipation_dispersion.m.
GNU General Public License v3.0
"""

import matplotlib.pyplot as plt
import numpy as np

from FD_taylor_coeff_func import coeff


# Time weights from the current derivative back to the oldest one.
WEIGHTS = {
    2: np.array([1.0]),
    3: np.array([25, -2, 1]) / 24,
    4: np.array([26, -5, 4, -1]) / 24,
}


def amplification(weights, s):
    """Solve the staggered time recurrence for one full time step."""
    if len(weights) == 1:
        return 1.0
    # Substitute z = sqrt(t) in the MATLAB equation for amplification t.
    # z**(2M-1) - z**(2M-3) = 2i*s*sum(w[j]*z**(2M-2-2j)).
    polynomial = np.zeros(2 * len(weights), dtype=complex)
    polynomial[0], polynomial[2] = 1, -1
    polynomial[1::2] = -2j * s * weights
    # The physical branch approaches +1 as the wavenumber approaches zero.
    z = min(np.roots(polynomial), key=lambda root: abs(root - 1))
    return abs(z)**2


def phase_ratio(weights, s, phase):
    """Find the phase speed relative to the physical wave speed."""
    # Solve sin(angle/2) = s * sum(w[j] * cos(j*angle)) by bisection.
    j = np.arange(len(weights))
    low, high = 0.0, np.pi
    for _ in range(60):
        angle = (low + high) / 2
        if np.sin(angle / 2) < s * (weights @ np.cos(j * angle)):
            low = angle
        else:
            high = angle
    return (low + high) / (2 * phase)


def curves(cfl, spatial_order=8, kh=2*np.pi/15, steps=2000):
    """Return amplitude and relative phase speed for each temporal order."""
    stencil = coeff(spatial_order)
    offsets = np.arange(len(stencil)) + 0.5
    spatial = stencil @ np.sin(kh * offsets)
    theta = np.arange(0, 2*np.pi, 0.01)
    for order, weights in WEIGHTS.items():
        # Leave gaps outside the range plotted by the MATLAB analysis.
        response = np.polynomial.polynomial.polyval(np.exp(1j * theta), weights)
        limit = np.max(np.abs(np.sin(theta/2) / response)) / np.sum(abs(stencil))
        amplitude = np.full(len(cfl), np.nan)
        speed = np.full(len(cfl), np.nan)
        for i, courant in enumerate(cfl):
            if courant <= limit:
                s = courant * spatial
                amplitude[i] = amplification(weights, s)**steps
                speed[i] = phase_ratio(weights, s, courant * kh) if courant else 2*spatial/kh
        yield order, amplitude, speed


if __name__ == "__main__":
    cfl = np.arange(0.01, 0.8, 0.05)
    steps = 2000
    fig, axes = plt.subplots(1, 2, figsize=(10, 4), layout="constrained")
    for order, amplitude, speed in curves(cfl, steps=steps):
        axes[0].plot(cfl, amplitude, ".-", label=f"M = {order}")
        axes[1].plot(cfl, speed - 1, ".-", label=f"M = {order}")
    axes[0].set(title="Dissipation", ylabel=f"Amplitude after {steps} steps")
    axes[1].set(title="Dispersion", ylabel="Relative phase speed error")
    for ax in axes:
        ax.set_xlabel("Courant number")
        ax.grid(alpha=0.25)
        ax.legend()
    plt.show()
