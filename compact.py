#!/usr/bin/env python3
"""Certify positivity of D on [0,52] in the Lieb-Liniger problem.

Run python3 compact.py using mpmath, numpy and scipy. Floating point routines
supply trial roots and trial solution vectors only. All acceptance tests use
Python integers, with exact rationals for the short cosine transform.
"""

import os

for variable in (
    "OMP_NUM_THREADS",
    "OPENBLAS_NUM_THREADS",
    "MKL_NUM_THREADS",
    "VECLIB_MAXIMUM_THREADS",
    "BLIS_NUM_THREADS",
):
    os.environ[variable] = "1"

from fractions import Fraction as Q
from math import factorial
from time import perf_counter
import mpmath as mp
import numpy as np
from scipy.linalg import lu_factor, lu_solve

S = 2**96
T = 2**192
N = 48
M = 32
mp.mp.dps = 90


def check(ok):
    if not ok:
        raise ArithmeticError("Certification test failed")


def invpi():
    # Machin's identity, alternating upper and lower bounds.
    def arc(a):
        lower = sum(Q((-1) ** i, (2 * i + 1) * a ** (2 * i + 1)) for i in range(32))
        return lower, lower + Q(1, 65 * a**65)

    a, b = arc(5)
    c, d = arc(239)
    lo, hi = 16 * a - 4 * d, 16 * b - 4 * c
    p = S // hi
    check(0 < lo and p == S // lo)
    return p


PIINV = invpi()


def cheb_values(x):
    # S**i times T_i(x/S)
    seq = [1, x]
    for _ in range(2, M + 1):
        seq.append(2 * x * seq[-1] - S * S * seq[-2])
    return seq


def cheb_nodes():
    nodes = sorted(int(S * mp.cos(mp.pi * (2 * i + 1) / (2 * M))) for i in range(M))
    prev = -S
    for x in nodes:
        check(prev < x - 1 < x + 1 < S)
        check(cheb_values(x - 1)[M] * cheb_values(x + 1)[M] < 0)
        prev = x + 1
    return nodes


def legendre(y):
    # i! T**i times P_i(y/T). Return the last two values.
    a, b = 1, y
    for i in range(2, N + 1):
        a, b = b, (2 * i - 1) * y * b - (i - 1) ** 2 * T * T * a
    return a, b


def gauss():
    # The N disjoint sign changes isolate all roots. Use Markov's
    # inequality on P_(N-1) to enclose each positive Gauss weight.
    trial = mp.gauss_quadrature(N, "legendre")[0]
    B = factorial(N - 1) * T ** (N - 1)
    g, w = [], []
    prev = -T
    for y in sorted(int(T * x) for x in trial):
        check(prev < y - 1 < y + 1 < T and abs(y) > 1)
        check(legendre(y - 1)[1] * legendre(y + 1)[1] < 0)
        prev = y + 1
        g.append(y * S // T)
        p = abs(legendre(y)[0])
        b = (N - 1) ** 2 * B // T
        check(p > b)
        u = 2 * (T * T - y * y) * B * B * S // (N * T * p) ** 2
        check(2 < u < S)
        check(
            (u - 2) * (N * T * (p + b)) ** 2
            <= 2 * (T * T - (abs(y) + 1) ** 2) * B * B * S
        )
        check(
            (u + 2) * (N * T * (p - b)) ** 2
            >= 2 * (T * T - (abs(y) - 1) ** 2) * B * B * S
        )
        w.append(u)
    check(len(g) == len(w) == N)
    return g, w


G, W = gauss()
C = cheb_nodes()


def K(x):
    # S times p(x/S), rounded with the certified approximation to 1/pi.
    return PIINV * S * S // (S * S + x * x)


def Kprime(x):
    # S times the derivative of p at x/S.
    return -2 * x * PIINV * S**3 // (S * S + x * x) ** 2


def sample(L):
    # Coordinates are (2j+1)*h + offset. Re-use kernel blocks
    # for equal differences of panel indices.
    p = max(1, (5 * L + 12 * S - 1) // (12 * S))
    check(0 <= L <= 52 * S and p <= 22)
    h = L // (2 * p)
    off = [h * g // S for g in G]
    x = [(2 * j + 1) * h + t for j in range(p) for t in off]
    w = [h * u // S for u in W] * p
    check(min(w) > 0 and sum(w) < 53 * S)
    n = len(x)
    k0 = [K(u) for u in x]
    blocks = [
        [K(t - u + 2 * j * h) for j in range(p - 1, -p, -1) for u in off] for t in off
    ]

    # Ordinary fast floating point approximation and one correction.
    X = np.array([u / S for u in x])
    dw = np.array([u / S for u in w])
    A = X[:, None] - X
    A *= A
    A += 1
    np.reciprocal(A, out=A)
    A *= -dw / np.pi
    A.ravel()[:: n + 1] += 1
    factor = lu_factor(A, overwrite_a=True)
    rhs = np.column_stack((np.ones(n), [u / S for u in k0]))
    trial = lu_solve(factor, rhs)
    z, r = [[int(v * S) for v in column] for column in trial.T]
    for iteration in range(2):
        check(max(map(abs, z + r)) <= 50 * S)
        wz = [wei * v for wei, v in zip(w, z)]
        wr = [wei * v for wei, v in zip(w, r)]
        rz, rr = [], []
        for i in range(n):
            # Entry j of row is K(x[i]-x[j]). Residuals are scaled by S**3.
            start = (p - 1 - i // N) * N
            row = blocks[i % N][start : start + n]
            rz.append((S - z[i]) * S * S + sum(map(int.__mul__, row, wz)))
            rr.append((k0[i] - r[i]) * S * S + sum(map(int.__mul__, row, wr)))
        if iteration == 0:
            res = np.column_stack(([v / S**3 for v in rz], [v / S**3 for v in rr]))
            dz, dr = lu_solve(factor, res).T
            z = [v + int(t * S) for v, t in zip(z, dz)]
            r = [v + int(t * S) for v, t in zip(r, dr)]
    check(max(map(abs, rz + rr)) * 10**20 < S**3)

    # Final quantities are exact rationals for the binary input.
    def dot(V, U):
        return Q(sum(map(int.__mul__, V, U)), S**3)

    z0 = 1 + dot(k0, wz)
    b = Q(K(0), S) + dot(k0, wr)
    a = Q(K(L), S) + dot((K(L - u) for u in x), wr)
    c = Q(Kprime(L), S) + dot((Kprime(L - u) for u in x), wr)
    F = Q(sum(wz), S * S)
    check(abs(z0) <= 10 and abs(F) <= 1300 and max(abs(a), abs(b), abs(c)) <= 1)
    return a * z0 * z0 + (c + a * b - 2 * a * a) * F


def certify(A, B):
    values = []
    for x in C:
        L = ((A + B) * S + (B - A) * x) // 2
        values.append(sample(L))
    coeff = [Q(0)] * M
    for x, v in zip(C, values):
        for j, t in enumerate(cheb_values(x)[:M]):
            coeff[j] += v * Q((1 if j == 0 else 2) * t, M * S**j)
    margin = coeff[0] - sum(map(abs, coeff[1:]))
    check(margin > Q(11, 10000))
    print(
        f"[{str(A):>3},{str(B):>3}]   {int(margin * 10**10) / 10**10:.10f}", flush=True
    )


if __name__ == "__main__":
    start = perf_counter()
    endpoints = [0, Q(1, 2), 1, 2, 4, 8, 16, 32, 52]
    print("interval      coefficient margin (truncated)")
    for lo, hi in zip(endpoints, endpoints[1:]):
        certify(lo, hi)
    # Extra pointwise check for the asymptotic comparison in Section 6.
    # The analytic error bound for this sample is 1/10**8 (Section 2).
    last = sample(52 * S)
    check(Q(119978, 10**8) < last < Q(119980, 10**8))
    print("With the analytic error, 0.00119977 < D(52) < 0.00119981.")
    print("All checks passed in %.2f seconds." % (perf_counter() - start))
