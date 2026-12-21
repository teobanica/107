"""Reproduce the two nominal guides and the leading scales in Sections 8-9.

SI units unless indicated. The limiting equivalents are illustrative at
positive q. Only the direct sufficient conditions are used for the guides.
"""

from math import exp, pi, sqrt

h = 6.62607015e-34
hbar = h / (2 * pi)
m = 1.44316e-25
a_s = 5.3e-9
gravity = 9.81
A0 = 1 / (8 * sqrt(2))
B0 = 9 / (64 * pi * 2**0.25)
v_star = 6 * A0 / (5 * B0)
X_star = v_star**4
C_star = B0 / (3 * v_star**5)
print(f"v_* = {v_star:.8f}, X_* = {X_star:.8f}, C_* = {C_star:.11g}")
print(f"Limiting gas parameter = {sqrt(X_star / 2) / pi:.7f}")
for frequency, waist in [(140, 3.6e-6), (130, 3.9e-6)]:
    omega = 2 * pi * frequency
    length = sqrt(hbar / (m * omega))
    q = (a_s / length) ** 2
    delta = 2 * (length / waist) ** 2
    max_force_ratio = omega**2 * waist / (2 * exp(0.5) * gravity)
    print(f"f = {frequency} Hz, w0 = {1e6 * waist:.1f} micrometers")
    print(
        f"  a_perp = {1e6 * length:.5f} micrometers, q = {q:.6g}, delta = {delta:.6g}"
    )
    print(
        f"  U0/h = {frequency / (2 * delta):.3f} Hz, maximum force / weight = {max_force_ratio:.6g}"
    )
    if not (0 < q <= 4e-5 and 0.1 <= delta < 1):
        raise ArithmeticError("Outside the direct bound in Theorem B")
    if frequency == 140:
        print(f"  frozen harmonic estimate for x at 70 Hz = {70 / (2 * frequency):.3f}")
        print("  Formal weak coupling extrapolation")
        print(
            f"    X_*/q^2 = {X_star / q**2:.5g}, line density = {X_star / (q**2 * a_s):.5g} per meter"
        )
        print(
            f"    C_* q^3 = {C_star * q**3:.5g}, depth in oscillator units = {1 / (2 * C_star * q**3):.5g}"
        )
