"""Optional symbolic cross-checks of the transverse and threshold calculations."""

import sympy as s

k, z, r, v, a, b, h = s.symbols("k z r v alpha beta lambda")
d = 1 + k
J = 1 - k * v
w = k * z * (1 + k * r)
variables = [k, z, r, v, a]
rates = [
    k * (d + h * d**2 - 3 * w),
    -z * k * (1 - z),
    d * (h * (1 - r) - r),
    v * d * (h + a - 1),
    d * b,
]


def dot(poly):
    return sum(poly.diff(x) * u for x, u in zip(variables, rates))


def check(value):
    if s.cancel(value) != 0:
        raise ArithmeticError("identity failed")


N = d**3 * (a - 2 * v) + 2 * v * d - 3 * k * v * w
check((N - d * a * J + dot(J)).subs(a, v * (2 + h)))
tau = 1 - 2 * v


def P(w):
    return 3 * d - s.Rational(3, 2) * (k + 10) * w + 3 * (5 - k) * w**2


R = (
    P(w)
    + 12 * w**2 * k * r * J / (1 + k * r)
    + tau**2 * d**4
    + tau
    * (d * (k + 2) * (1 + k - k**2) + s.Rational(3, 2) * (k + 4) * w + 3 * k * w**2)
    + h * d**2 * (d * J + 4 * d**2 * v**2 - 6 * (3 + v - 2 * k * v) * w)
    + h**2 * d**4 * (3 + 2 * v + v**2 - 2 * k * v)
)
check((J * dot(N) - N * dot(J)).subs(a, v * (2 + h)) - d**4 * J * b - k * v * R)
y = s.Symbol("y")
check(P((1 - y**2) / 2) - s.Rational(3, 4) * ((2 + 3 * y**2 - y**4) * k + 5 * y**4 - 1))
# The intermediate k range in the guide theorem.
kbound = 5 * y * (1 - y**2) / (10 * y - 1)
check(
    4 * (10 * y - 1) * P((1 - y**2) / 2).subs(k, kbound)
    - 3 * (1 + 5 * y**3 - 5 * y**4 + 30 * y**5 + 5 * y**7)
)
# At a zero of C in Section 7, kv=1.
check((dot(k * v) - d * (a + h * (k + 2)) + 3 * w).subs(v, 1 / k))
# Sufficient small-q coefficient after taking sixth powers.
if not 930**6 * s.Rational(284, 10**8) ** 3 < 5 * s.Rational(6, 5) ** 6:
    raise ArithmeticError("small-q coefficient too large")
print("Curvature identities passed.")
X, l = s.symbols("X ell", positive=True)
A = 1 / (8 * s.sqrt(2))
B = 9 / (64 * s.pi * 2 ** s.Rational(1, 4))
R1 = (
    s.sqrt(X) / (2 * s.sqrt(2))
    - l * X**2
    - 4 * X ** s.Rational(3, 4) / (3 * s.pi * 2 ** s.Rational(1, 4))
)


def logder(f):
    return X * s.diff(f, X)


check(
    X * logder(logder(s.sqrt(X) * R1.diff(X, 2)))
    + A
    - B * X ** s.Rational(1, 4)
    + l * X ** s.Rational(3, 2) / 2
)
u = s.Symbol("u")
C = B / 3 * (5 * B / (6 * A)) ** 5
p = -A + B * u - C * u**6 / 2
check(p.subs(u, 6 * A / (5 * B)))
check(p.diff(u).subs(u, 6 * A / (5 * B)))
print("Threshold identities passed. C_* =", C.evalf(15))
