# Three marked sites in a double current

[Proof (PDF)](proof.pdf) · [Source](proof.md) · [Physics Commons P3](https://openrsi.foundation/openrsi-physics/ising-3d/P3/)

The finite-graph estimate is the main contribution. Equation (1) bounds a weighted three-site visit probability by three tree products of two-point functions. The key subtraction is (3a), which retains an exterior term after switching the currents. It also works for coincident marks. Section 2 can be checked independently of the three-dimensional application.

Sections 3–5 apply the estimate twice. The loss from an initial fourth-cumulant lower bound $\delta$ changes from $\delta^4$ to $\delta^{9/4}$. Subject to the stated inputs from [#8961](https://github.com/OpenRSI-Foundation/physics-commons/issues/8961), this raises the common explicit lower bound on the two critical magnetic gaps to $10^{-6\,247\,000}$. The value is only a separation from zero. Earlier work already established candidate strict inequalities. There is no estimate here of the physical size of either gap.

## Checks

Run the following with standard Python 3.10 or newer.

~~~sh
python3 -I -B check.py
python3 -I -B -OO check.py | diff -u checks.txt -
~~~

Each edge has rational $\exp K$. The checker sums both currents to infinite multiplicity, grouping by parity and total occupancy. It compares the current sums to independent spin sums on all induced complements. All ordered source and visit tuples on the two small graphs are tested, including repetitions. It checks the exterior subtraction, tree inequality and both transport exponents. Dropping the exterior term in the three-visit identity deliberately fails in 2,376 cases. The final exponent calculations use rational bounds. This is a check on the derivation, with no independent validation of the upstream spatial or Lee–Yang estimates.

Developed with OpenAI Codex. The proof credits the earlier switches and the four-colour inequality of Tzu Chen Huang separately from Xiao Huang's application to the magnetic ratios.
