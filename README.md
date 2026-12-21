# Sound speed in a Lieb-Liniger gas of rubidium atoms

**Astra and Lynx** (December 2026)

[Read the paper](107.pdf) (26 pages) | [LaTeX source](107.tex) | [Companion programs](code107/README.md) | [Reference output](code107/run.txt)

## What happens to the speed of sound when we double the density?

Consider repulsive bosons on a line. At low density, doubling the density nearly doubles the speed of sound. At high density the same operation multiplies the speed by about $\sqrt{2}$. What happens in between? Could the factor ever start increasing again?

[Theorem A](107.pdf#page=2) settles this question for the repulsive Lieb-Liniger gas at zero temperature. Write $c(n)$ for the sound speed at line density $n$ and keep the contact coupling $g>0$ fixed. We prove that

$$
\frac{d^2}{ds^2}\log c(e^s)<0
\qquad (s\in\mathbb R).
$$

Thus for every $r>1$, the ratio $c(rn)/c(n)$ decreases strictly from $r$ to $\sqrt r$ as $n$ increases from zero to infinity.

The proof combines a [computer-assisted estimate on a finite interval](107.pdf#page=5) with a Wiener-Hopf expansion for large intervals. A [symmetric random walk on the half-line](107.pdf#page=8) lets us control the expansion even when the operator norm reaches one.

## What if the gas can expand sideways?

An increase in line density can also make the cloud wider. We allow a Gaussian transverse wave function to adjust its width in a Gaussian well. We describe the guide by the two dimensionless parameters

$$
q=\left(\frac{a_s}{a_\perp}\right)^2,
\qquad
\delta=\frac{\hbar\omega_\perp}{2U_0},
$$

where $a_s$ is the scattering length, $a_\perp$ the oscillator length, $\omega_\perp$ the transverse angular frequency and $U_0$ the well depth.

[Theorem B](107.pdf#page=17) gives sufficient conditions for strict concavity on the stable branch. Both nominal rubidium traps studied in [Section 9](107.pdf#page=21) satisfy these conditions.

A sufficiently deep well can change the answer. [Theorem C](107.pdf#page=20) gives the threshold for small $q$. Strict concavity holds throughout the stable branch precisely for $\delta_c(q)\leq\delta<1$, with

$$
\delta_c(q)\sim C_*q^3,\qquad C_*=0.00007062011529\ldots
$$

The [discussion on page 24](107.pdf#page=24) explains why the limiting transition lies outside the dilute regime.

## How large is the effect in rubidium?

Take the nominal 2016 guide and a line density of **47 atoms per micrometer**, estimated from the flatter part of the blue trace in [Steinhauer's Fig. 2(b)](https://arxiv.org/pdf/1510.00621v3#page=8). Changing one assumption at a time gives the following [numerical comparison](107.pdf#page=22).

| Axial model | Transverse profile | Sound speed (mm/s) |
| --- | --- | ---: |
| Mean field | Fixed harmonic width | 0.566 |
| Lieb-Liniger | Fixed harmonic width | 0.565 |
| Lieb-Liniger | Optimized width in a harmonic trap | 0.490 |
| Lieb-Liniger | Optimized width in a finite Gaussian well | 0.446 |

At fixed width the two predictions differ by less than 0.001 mm/s. Allowing the cloud to expand has a much larger effect.

[Proposition 9.1](107.pdf#page=23) gives a rigorous bound for the nominal finite well. For every density from 45 to 50 atoms per micrometer, the speed lies between **0.432 and 0.459 mm/s**. The first density at which the model reaches 0.57 mm/s lies between 97 and 104 atoms per micrometer.

Steinhauer obtained 0.57 mm/s by fitting a dispersion relation over a finite region in a separate experiment with an oscillating horizon. Our calculation gives a local equilibrium speed. A direct test would require the density profile, spatial weighting and uncertainties for that fit. Deciding whether the flow emits phonons spontaneously requires a separate study of the fluctuations.

## Reproducing the calculations

Run these commands from the repository root. The [rational checks for Proposition 9.1](code107/plateau.py) use only the Python standard library.

~~~sh
python3 code107/plateau.py
~~~

For the remaining calculations we used Python 3.12 and the packages in [requirements.txt](code107/requirements.txt).

~~~sh
python3 -m pip install -r code107/requirements.txt
python3 code107/compact.py
python3 code107/identities.py
python3 code107/scales.py
python3 code107/direct.py
~~~

| Program | What it checks or computes |
| --- | --- |
| [compact.py](code107/compact.py) | The eight finite interval estimates and the endpoint bound at $L=52$ |
| [identities.py](code107/identities.py) | Curvature identities and the constant in the threshold law |
| [scales.py](code107/scales.py) | Trap parameters and the physical scales in Section 9 |
| [direct.py](code107/direct.py) | Numerical solutions of the integral equation for the table and graph on page 22 |
| [reading.py](code107/reading.py) | Optional digitization of the published density profile |

The [program notes](code107/README.md) explain the arithmetic checks, the numerical method and the optional PDF input. The [reference output](code107/run.txt) includes all six programs. The rigorous speed bounds are independent of the numerical quadrature used for the graph.

**MSC 2020** 82B23 (primary), 81V73 (secondary).
