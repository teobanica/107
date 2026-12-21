"""Rational checks for the nominal 2016 guide.

Densities are inputs in atoms per micrometer. Speeds are in millimeters
per second. The bounds in the paper extend the pointwise checks to
intervals via strict log-concavity in log density.
"""

from fractions import Fraction as Q


def check(ok):
    if not ok:
        raise ArithmeticError("Plateau bound failed")


h = Q("6.62607015e-34")
mass = Q("1.44316e-25")
frequency = 140
waist = Q("3.6e-6")
a_s = Q("5.3e-9")
factor = 10**6 * h * frequency / mass
qmax = Q("3.39e-5")
dmin, dmax = Q(".128"), Q(".129")

# The bounds on q and delta follow by monotonicity in pi.
for pi in (Q(333, 106), Q(355, 113)):
    radius_sq = h / (4 * pi**2 * mass * frequency)
    check(0 < a_s**2 / radius_sq < qmax)
    check(dmin < 2 * radius_sq / waist**2 < dmax)


def node(n, eps, yl, yh, lo, hi):
    eps, yl, yh, lo, hi = map(Q, (eps, yl, yh, lo, hi))
    x = a_s * n * 10**6
    check(dmax**2 * (1 + 2 * x) < 1)
    gmax = 2 * qmax * (1 - dmin) / x
    check(gmax < Q(".00168") and Q("1.45") ** 2 * gmax < eps**2)
    check(0 < yl < yh and 0 < eps < 1)
    check(yl**2 * (1 + 2 * x) < 1 < yh**2 * (1 + 2 * (1 - eps) * x))
    tl, th = yl - dmax, yh - dmin
    Dl, Dh = yh ** (-3) - eps * x / tl, yl ** (-3)
    check(0 < tl < th and 0 < Dl < Dh)
    lower = factor * (2 * (1 - eps) * x * tl - x**2 / Dl)
    upper = factor * (2 * x * th - (1 - eps) ** 2 * x**2 / Dh)
    check(0 < lo and lo**2 < lower < upper < hi**2)
    print(f"n = {n:3d}     {float(lo):.4f} < speed < {float(hi):.4f} mm/s")
    return lo, hi


node(40, ".025", ".8380", ".8412", ".413", ".423")
node(45, ".023", ".8228", ".8260", ".432", ".442")
node(47, ".023", ".8169", ".8202", ".439", ".449")
node(50, ".023", ".8084", ".8117", ".449", ".459")
node(60, ".021", ".7818", ".7851", ".479", ".489")
a = node(97, ".016", ".7021", ".7051", ".559", ".5697")
b = node(104, ".016", ".6896", ".6926", ".5706", ".582")
check(a[1] < Q(".57") < b[0])

# Upper bound at ANY stable stationary width, including delta = 0.
# The paper proves monotonicity of the upper bound in x.
xlo, xhi = a_s * 10**6 * 40, a_s * 10**6 * 60
alpha = Q(".974")
gmax = 2 * qmax / xlo
check(gmax < Q(".00032") and Q("1.45") ** 2 * gmax < (1 - alpha) ** 2)
# Enclose the two inverse square roots in opposite directions.
yl, yh = Q(".7818"), Q(".7859")
check(yl**2 * (1 + 2 * xhi) < 1 < yh**2 * (1 + 2 * alpha * xhi))
upper = factor * (2 * xhi * yh - alpha**2 * xhi**2 * yl**3)
check(upper < Q(".541") ** 2)
print(
    "All depths at fixed frequency, 40 <= n <= 60, stable points: speed < 0.541 mm/s."
)
