"""Numerical illustration via the Lieb-Liniger integral equation.

The comparison between quadrature orders is a diagnostic only.
The proof of Proposition 9.1 uses plateau.py instead.
"""

import os

for key in ("OPENBLAS_NUM_THREADS", "OMP_NUM_THREADS", "MKL_NUM_THREADS"):
    os.environ[key] = "1"
import numpy as np
from scipy.linalg import solve
from scipy.optimize import brentq
from math import pi, sqrt, ceil
from functools import lru_cache

m = 1.44316e-25
h = 6.62607015e-34
f = 140
a = 5.3e-9
s = 1e3 * sqrt(h * f / m)
r2 = h / (4 * pi**2 * m * f)
q = a**2 / r2
delta = 2 * r2 / (3.6e-6) ** 2


@lru_cache(None)
def nodes(order):
    return np.polynomial.legendre.leggauss(order)


def kernel(x):
    return 1 / (np.pi * (1 + x * x))


def LL(L, order=16, step=2.4):
    # Even solution on [-Q,Q]. Quadrature covers [0,Q].
    Q = L / 2
    panels = ceil(Q / step)
    z, w = nodes(order)
    r = Q / (2 * panels)
    pts = (r * (2 * np.arange(panels)[:, None] + 1 + z)).ravel()
    weight = r * np.tile(w, panels)
    sw = np.sqrt(weight)
    matrix = (
        -sw[:, None] * (kernel(pts[:, None] - pts) + kernel(pts[:, None] + pts)) * sw
    )
    matrix[np.diag_indices_from(matrix)] += 1
    # Second source is k^2, so the endpoint ratio gives dM/dF.
    roots = solve(
        matrix,
        sw[:, None] * np.column_stack([np.ones_like(pts), pts**2]),
        assume_a="pos",
        overwrite_a=True,
    )
    F, M = 2 * (sw @ roots)
    Z, T = np.array([1.0, Q**2]) + ((kernel(pts - Q) + kernel(pts + Q)) * sw) @ roots
    gamma = 2 * pi / F
    e = gamma**2 * M / F
    # Differentiate M=F**3*e(2*pi/F)/(4*pi**2). Use the endpoint
    # formula for Astar to obtain gamma*e'' without finite differences.
    ep = 3 * e / gamma - gamma * T / Z
    Astar = 2 * pi**2 / Z**4
    g_epp = (Astar - 6 * e) / gamma + 4 * ep
    return gamma, ep, Astar, g_epp


def speed(n, d=delta, order=16, step=2.4):
    x = n * a * 1e6
    # The weak-coupling equivalent is used only to set the initial bracket.
    L0 = 4 / sqrt(2 * q * ((1 + 2 * x) ** (-0.5) - d) / x)

    def station(L, outputs=False):
        g, ep, As, g_epp = LL(L, order, step)
        u = g / (2 * q)
        t = u * x
        y = t + d
        if not outputs:
            return y ** (-2) - 1 - 2 * x * ep
        W = ep - g_epp
        Delta = y ** (-3) + g_epp / u
        if Delta <= 0 or As / (2 * q) <= W**2 / Delta:
            raise ArithmeticError("Unstable stationary width")
        return s * x * sqrt(As / (2 * q) - W**2 / Delta), t, g

    L = brentq(station, 0.95 * L0, 1.05 * L0, xtol=1e-8)
    return station(L, True)


def fixed_width(n, order):
    """Fixed harmonic ground state (t = 1), still using the full axial equation."""
    x = n * a * 1e6
    target = 2 * q / x
    L0 = 4 / sqrt(target)
    L = brentq(
        lambda length: LL(length, order)[0] - target, 0.95 * L0, 1.05 * L0, xtol=1e-8
    )
    return s * x * sqrt(LL(L, order)[2] / (2 * q))


if __name__ == "__main__":
    print("Numerical comparison in mm/s (Gauss-Legendre orders 14 and 19)")
    print("  n   finite   harmonic  fixed LL  frozen MF  t_finite t_harmonic")
    for n in sorted({*range(40, 105, 5), 47, 97, 104}):
        approx = []
        for d in (delta, 0.0):
            coarse = speed(n, d, 14)
            fine = speed(n, d, 19)
            if max(abs(x - y) for x, y in zip(coarse, fine)) > 1e-6:
                raise ArithmeticError(f"Check quadrature at n={n}, delta={d}")
            approx.append(fine)
        (finite, tf, _), (harmonic, th, _) = approx
        fixed = fixed_width(n, 19)
        if abs(fixed - fixed_width(n, 14)) > 1e-6:
            raise ArithmeticError(f"Check fixed-width quadrature at n={n}")
        frozen = s * sqrt(2 * n * a * 1e6)
        print(
            f"{n:3}  {finite:.6f}  {harmonic:.6f}  {fixed:.6f}  {frozen:.6f}   {tf:.6f}  {th:.6f}",
            flush=True,
        )
