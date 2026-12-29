# High visit moments for the three-dimensional Ising model

[Proof](proof.md) · [PDF](proof.pdf) · [Physics Commons P3](https://openrsi.foundation/openrsi-physics/ising-3d/P3/)

This note extends [#13267](https://github.com/OpenRSI-Foundation/physics-commons/issues/13267). It gives a way to use arbitrarily high odd moments in the two transports of a local fourth-cumulant bound $\delta$ in [Xiao Huang #8961](https://github.com/OpenRSI-Foundation/physics-commons/issues/8961). The power loss becomes $(n/(n-1))^2$ for every fixed odd $n\ge3$. Allowing the moment order to depend on the input gives the uniform bound
$$
 D_4\ge c_0\frac{\delta}{(1+\log(1/\delta))^{59}}s^3 X_s^2 .
$$
The constant is independent of $\delta$ with other hypotheses fixed. This dependence on the input is the main result.

Two elementary observations drive the proof. An odd set of visits allows a direct switch to two even spin moments. That estimate suffices for separated marks. Whenever a configuration carries too much mass in a small neighborhood to apply it, induction on the size of the cube pays for the contribution. The argument is used first for visits within a cube, then for products of two visit averages as the center varies. The second application uses $47/16<3$.

With the specific prior inputs listed in Section 3 and the Lee–Yang stability result in Section 5, a fixed order $n=1001$ gives a common explicit gap of $10^{-2\,790\,100}$ for the two ratios. This bound only quantifies strict separation from the endpoints. It does not estimate the physical values of the ratios.

## Verification

Run these commands with standard Python 3.10 or newer.

~~~sh
python3 -I -B check.py
python3 -I -B -OO check.py | diff -u checks.txt -
~~~

The checker adapts the exact spin and current enumerator of #13267. Each edge has rational $\exp K$. Grouping by parity and occupancy includes all current multiplicities. The tests cover 15,411 combinations of ordered endpoints and multisets of marks of sizes 3, 5 and 7, including coincidences. The switch inequality is strict in 11,364 of those cases. There are 3,524 transport tests at orders 2, 3, 5 and 7, along with 4,096 sample mass distributions for the geometric alternatives. The large-order scalar estimates are checked with integers and rational numbers. These diagnostics do not verify the analytic arguments or the upstream inputs.

Developed with OpenAI Codex. The note credits the earlier switches and four-colour count of Tzu Chen Huang and the spatial and magnetic estimates of Xiao Huang.
