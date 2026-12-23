"""Exact covariance of 3-D Perlin / fBm noise, averaged over lattice offset and orientation.

With independent lattice gradients of covariance I/3 (isotropic unit vectors), one Perlin octave is a
convolution N(x) = sum_c g_c . phi(x - c), phi(v) = v prod_i h(v_i), h(t) = 1 - fade(|t|) on [-1, 1].
Averaged over a uniform offset its covariance is the autocorrelation of phi, which factorises over the axes:

    C1(r) = (1/3) sum_a B(r_a) prod_{i != a} A(r_i),
    A(t) = int h(s) h(s+t) ds,   B(t) = int s h(s) (s+t) h(s+t) ds.

Octaves are independent, so C(r) = sum_o p^(2o) C1(2^o r). A Haar-random rotation averages C over directions
and leaves the isotropic kernel rho(r) = <C(r u)>_u / C(0). As an autocorrelation it is positive semidefinite.
This is the K of the matched Gaussian in the limit of infinitely many calibration draws and gradient tables.
"""

from __future__ import annotations

from functools import lru_cache

import numpy as np

from perlin_mole.noise.perlin import _fade

R_SUPPORT = 2.0 * np.sqrt(3.0)  # C1 vanishes once any |r_i| >= 2


@lru_cache(maxsize=1)
def _axis_tables(n: int = 4000) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    """A(t) and B(t) on t = 0..2 by the trapezoidal rule (integrands vanish smoothly at the ends)."""
    ds = 1.0 / n
    s = np.arange(-n, n + 1) * ds
    h = 1.0 - _fade(np.abs(s))
    sh = s * h
    m = 2 * n + 1
    lags = np.arange(0, 2 * n + 1, 4)
    a = np.array([np.dot(h[: m - k], h[k:]) * ds for k in lags])
    b = np.array([np.dot(sh[: m - k], sh[k:]) * ds for k in lags])
    return lags * ds, a, b


def octave_covariance(r: np.ndarray) -> np.ndarray:
    """C1 at displacement vectors ``r[..., 3]``."""
    t, a, b = _axis_tables()
    x = np.abs(np.asarray(r, dtype=np.float64))
    fa, fb = np.interp(x, t, a, right=0.0), np.interp(x, t, b, right=0.0)
    return (
        fb[..., 0] * fa[..., 1] * fa[..., 2]
        + fa[..., 0] * fb[..., 1] * fa[..., 2]
        + fa[..., 0] * fa[..., 1] * fb[..., 2]
    ) / 3.0


def _sphere(n: int) -> np.ndarray:
    i = np.arange(n) + 0.5
    z = 1.0 - 2.0 * i / n
    phi = np.pi * (1.0 + np.sqrt(5.0)) * i
    rho = np.sqrt(1.0 - z**2)
    return np.stack([rho * np.cos(phi), rho * np.sin(phi), z], axis=1)


@lru_cache(maxsize=8)
def radial_table(octaves: int = 2, persistence: float = 0.5, dr: float = 0.005) -> tuple[np.ndarray, np.ndarray]:
    """(r, rho(r)) for the orientation-averaged correlation of the fBm field, r in lattice units."""
    r = np.arange(0.0, R_SUPPORT + 2 * dr, dr)
    u = _sphere(2000)
    c1 = np.array([octave_covariance(ri * u).mean() for ri in r])
    c = sum(persistence ** (2 * o) * np.interp(r * 2.0**o, r, c1, right=0.0) for o in range(octaves))
    return r, c / c[0]


def perlin_kernel(r: np.ndarray, octaves: int = 2, persistence: float = 0.5) -> np.ndarray:
    """Exact isotropic correlation rho(r) of the randomly rotated and shifted fBm field."""
    t, k = radial_table(octaves, persistence)
    return np.interp(np.asarray(r, dtype=np.float64), t, k, right=0.0)


def exact_correlation(coords: np.ndarray, corr_length: float, octaves: int = 2, persistence: float = 0.5) -> np.ndarray:
    """Exact correlation matrix of the formulation-B kick at torsion sites ``coords`` (n, d)."""
    d = np.linalg.norm(coords[:, None] - coords[None], axis=-1) / corr_length
    return perlin_kernel(d, octaves, persistence)
