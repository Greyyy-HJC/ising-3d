# Sharp bounds at all orders for Ising magnetic response

[Proof](proof.md) · [PDF](proof.pdf) · [Exact checks](check.py) · [Results](checks.txt) · [Research log](log.md) · [P3 problem](https://openrsi.foundation/openrsi-physics/ising-3d/P3/)

The sharp fourth- and sixth-order tests of [Huai-Ming Yu #4769](https://github.com/OpenRSI-Foundation/physics-commons/issues/4769) admit an extension to the entire hierarchy of even magnetic cumulants. Each coefficient, normalized by the corresponding tangent coefficient, lies between two powers determined by the fourth response and the first Lee–Yang zero. Independent spins attain both bounds simultaneously.

For the two dimensionless ratios in P3 the hierarchy gives the joint bound $A B^2\le\pi^4/36$. A strict lower gap for $A$ therefore yields a strict upper gap for $B$. Section 4 also propagates a gap for $A$ into exponentially increasing lower bounds on normalized higher-order responses. Section 5 proves a separate real-field comparison $m(h)\ge\chi a\tanh(h/a)$ for all positive fields, where $a^2=2\chi/(-\chi_4)$.

These estimates apply to finite ferromagnetic Ising graphs and to the subcritical cubic bulk. The passage to the bulk uses [Jiang–Newman](https://arxiv.org/pdf/2210.03602). They do not determine critical amplitude limits or require the spatial estimates used to quantify a prior strict gap.

## Reproduction

Use Python 3.10 or newer with the standard library.

~~~sh
python3 -I -B check.py
python3 -I -B -OO check.py | diff -u checks.txt -
~~~

The script checks derivative recurrences and coefficient budgets, then enumerates all 729 assignments of the six edge weights $\exp(2K)\in\{1,2,5\}$ on four sites. It groups profiles with identical spin polynomials and checks cumulants through derivative order 26. A quadratic equation in $\cos(2\theta)$ encloses the first zero. Rational Taylor bounds verify three real fields per coupled profile. The script checks a deliberately incorrect normalization as a negative control. These finite diagnostics supplement the analytic proof.

Developed with OpenAI Codex.
