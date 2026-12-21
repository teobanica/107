# Sound speed in a Lieb-Liniger gas of rubidium atoms

Run the checks and the numerical comparison from this directory.

    python3 -m pip install -r requirements.txt
    python3 compact.py
    python3 identities.py
    python3 scales.py
    python3 plateau.py
    python3 direct.py

These five scripts contain all their inputs. A reference run is recorded in `run.txt`.
The scripts use the arguments in the paper. They do not independently verify every analytic estimate.

## Finite interval and endpoint comparison

The certificate is in `compact.py`.
The test run used Python 3.12.16, NumPy 2.3.5, SciPy 1.17.0 and mpmath 1.3.0.
The elapsed time depends on the processor.

The script computes the Chebyshev coefficient margins for D on eight
intervals covering [0,52]. It generates all data internally. There is no
network access or separate input. Floating point routines propose roots
and trial vectors. Sign brackets, weight enclosures, residual checks,
endpoint expressions and coefficient tests use integers or fractions.
A failed bound stops the script with an exception. The extra sample at L = 52 uses the
same arithmetic and the pointwise error in Section 2 to certify the interval
in Section 6. This pointwise check makes no assertion about where the
minimum on [0,52] occurs.

In the notation of the manuscript, K and Kprime are integer approximations
to S times p and its derivative, respectively, evaluated at the input
divided by S. The arrays z and r represent S times the trial solutions
for Z and W. The continuous approximation estimates are in the section
on the finite interval.

## Symbolic checks

Run `python3 identities.py` with SymPy installed (tested with 1.14.0).
It verifies the two curvature identities in Section 7 and the limiting
polynomial, critical constant and double root in Section 8. It also checks
the middle case of Theorem 7.4, the derivative identity at the stability
boundary and the sufficient coefficient 2.84e-6. A successful run prints

    Curvature identities passed.
    Threshold identities passed. C_* = 7.06201152906452e-5

These checks use the differential relations in Section 7 and the minimized
energy expansion in Section 8 as inputs. They do not prove the inequalities
or the uniform estimates in those sections.

## Physical scales and conditional speed bounds

The script `scales.py` reproduces the trap parameters, the maximum optical
force divided by the atomic weight and the illustrative small-q scales.
It uses floating point arithmetic. The asymptotic scales have no finite-q
error estimate here.

The script `plateau.py` verifies the inequalities in Proposition 9.1 and
the upper bound with variable depth by rational arithmetic. The bounds
333/106 < pi < 355/113 suffice. Theorem 7.4 extends the pointwise checks
for the nominal trap to density intervals as explained in the proof.
Both scripts use only the Python standard library. The conversion of the
70 Hz energy scale in `scales.py` assumes a frozen harmonic profile. It
plays no role in the proof.

## Numerical comparison

At each line density (atoms per micrometer), `direct.py` prints speeds
in mm/s for a finite Gaussian well, the harmonic limit, the Lieb-Liniger
gas with fixed harmonic width, and frozen mean field theory. The first
two columns allow the transverse width to relax. The final two columns
show the corresponding inverse squared widths in oscillator units.
The plot in Section 9 joins the finite, harmonic and fixed LL columns
by straight segments, with a dashed line at the reported 0.57 mm/s.

The script solves the even integral equations for Z and T by composite
Gauss-Legendre quadrature. It uses dM/dF = T(Q)/Z(Q) and the dressed charge
identity in Section 1 to evaluate the derivatives without finite differences.
In the first two models, a scalar root search imposes stationarity, and
the Schur complement gives the speed. Orders 14 and 19 are compared for
consistency. These floating point values are illustrative. The rational
bounds are independent of this script.

## Optional reading of the published profile

For the graphical input to Section 9, use the public PDF of
[arXiv:1510.00621v3](https://arxiv.org/pdf/1510.00621v3#page=8).
The PDF is not included. With this file saved locally, run

    python3 -m pip install PyMuPDF==1.26.6
    python3 reading.py /path/to/1510.00621v3.pdf

The last three lines of `run.txt` record this optional step. The script
selects the blue trace in the main panel of Fig. 2(b) and takes the median
blue row in each image column. The horizontal origin is at column 585
with about 152 pixels per 20 micrometers. Rows 475 and 285 correspond
to 0 and 80 atoms per micrometer. Coordinates start at zero in the
embedded 1120 by 1160 pixel image.

The central part, from -8 to -4 micrometers, suggests a representative
density near 47 atoms per micrometer. We use 45 to 50 around that value
and 40 to 60 to include the sloping ends. These are illustrative inputs.
Digitization does not recover experimental uncertainties or the spatial
weighting of the dispersion fit.

## Guide for an independent review

- Section 2 combines the finite tests with analytic interpolation and
  quadrature errors. Check the transfer from residuals to endpoint values.
- Sections 3 and 4 pass to the undamped factors, then use a killed walk
  to justify the endpoint series at operator norm one. The argument needs
  a weighted supremum bound on the exterior datum.
- Sections 5 and 6 pass to the simplex mixture, compare derivatives on
  a complex disk, and integrate the small-argument expansion over all odd
  orders. The summability of the second entropy moment matters here.
- Sections 7 and 8 use the localization inequality to place all possible
  changes of sign in a fixed compact interval after rescaling, for scaled
  depths bounded below by half the limiting critical value.
