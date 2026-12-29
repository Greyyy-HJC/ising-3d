# A joint shell comparison for the simple-cubic Ising critical point

[Proof](proof.md) · [PDF](proof.pdf) · [Finite mass calculation](shell/layers-five.md) · [Ratio check](shell/ratio.py) · [27-graph replay](dyadic/replay.py)

For [PC-90692, block N8](https://openrsi.foundation/openrsi-physics/ising-3d/N8/), the proposed interval is
$0.2189100927886391 < \beta_c < 0.22400772$.
The lower endpoint gains $1.2772515\times 10^{-9}$ over [K. Hübner #398130](https://github.com/lefttosolve2/open-math-agents/pull/398130). The new comparison takes the difference of numerator and proposed ratio times denominator *before* applying Griffiths monotonicity to each spin product. The C++ contraction and integer Walsh sums replace the binary64 matrix-product premise in that lower verifier. The upper bound belongs to [Hübner #398135](https://github.com/lefttosolve2/open-math-agents/pull/398135). The analytic arguments of both proposals remain inputs.

## Reproduction

Run from this directory using Python 3.12, NumPy 2 and g++ with C++17 and unsigned 128-bit support. Use assertions. The wrapper at the repository root shows an isolated environment example. The quick check below only verifies the new inference from the stored masses. The second command computes every stored mass again, compares all entries, and tests a separate elimination order. The third replays the lower certificate using integer dyadics, including all 27 signed graphs. The fourth replays the upstream upper certificate. Its diagnostic timing lines vary by machine.

~~~sh
set -eo pipefail
python3 -I -B shell/ratio.py | diff -u shell/ratio-output.txt -
python3 -I -B shell/check_stars.py --workers 4 --alternate | diff -u shell/check-output.txt -
N8_WORKERS=4 python3 -I -B dyadic/replay.py 2>&1 | diff -u dyadic/output.txt -
python3 -I -B huebner21-8/run.py | diff -u huebner21-8/replay.txt -
~~~

An optional independent calculation using python-flint and unrestricted integer tensors checks six masses, including both boundary laws.

~~~sh
python3 -I -B shell/exact_samples.py | diff -u shell/exact-output.txt -
~~~

The original Hübner files and their unmodified replay logs are in [huebner21-7](huebner21-7/) and [huebner21-8](huebner21-8/). The original lower program uses binary64 and is available for comparison. The new replay uses the same witness and changes the contraction and rounding procedure. The resulting residual digest can differ. The acceptance condition is zero deficit. See [the adapter notes](dyadic/README.md).

## Earlier calculations

The [252-site cylinder calculation](cylinder.md) and its [PDF](cylinder.pdf) give a weaker bound with the original lower verifier. Run `check.py` and `crosscheck_shell.py` for that version. The [alternative calculation](alternative/) uses only the older [#10616](https://github.com/OpenRSI-Foundation/physics-commons/issues/10616) inputs and gives $0.2189015682422764 < \beta_c < 0.224147034$. These are comparisons for the same submission.

Developed with OpenAI Codex. This is a proposed partial result subject to mathematical review.
