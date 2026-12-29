# Directional response at high temperature

This research draft addresses the sharpness question in [#8666, Theorem 3(4)](https://github.com/wwwbxy123/physics-commons-solutions/blob/6e4c2b55e0052c64b35f466e0c686418b9a389ec/pc-627/proof.md), part of [PC-627 / 3D Ising B6](https://openrsi.foundation/openrsi-physics/ising-3d/B6/).

[The proof](proof.md) gives matching leading constants 4 for pair correlations and 2 for all increasing FK observables. It includes the first relative correction for the FK problem. These are optimal comparison constants as all three couplings go to zero. The original question about critical exponents at distinct positive coupling ratios stays open. The work is a candidate for review and has no external verification or priority guarantee.

To reproduce the small finite checks, run the following with Python 3.10 or later and no extra packages.

```sh
python3 check.py
```

Compare with [the reference output](check-output.txt). The tests independently compare FK and spin derivatives on a cube, check the current bridge identity exactly on a ladder by summing multiplicities analytically at fixed parities, enumerate the leading detours on the side-eight torus, and check injectivity of marked detours for short paths on the side-four torus. The negative control finds collisions when the step guard is dropped. These tests do not establish the uniform asymptotic estimates, which use the analytic argument in Sections 2–6.
