# A lower-bound refinement for the 3D Ising critical coupling

[Manuscript](proof.md) · [PDF](proof.pdf)

Two calculations use different inputs. They should not be counted as independent solutions.

* **Main result.** The positive shell correction plus a $21\times12$-site cylinder calculation improves the lower side of [Hübner's 28 December proposal](https://github.com/lefttosolve2/open-math-agents/pull/398130) by $1.890793\times10^{-10}$. This gives $\beta_c>0.2189100917004669$, subject to the upstream proof and the binary64 conditions of its Appendix D. The upper side $0.22400772$ belongs entirely to [Hübner's other proposal](https://github.com/lefttosolve2/open-math-agents/pull/398135). The two external proposals were open at the time of the check.
* **Alternative.** A smaller [exact-arithmetic refinement](alternative/README.md) of [Physics Commons #10616](https://github.com/OpenRSI-Foundation/physics-commons/issues/10616) gives $\beta_c>0.2189015682422764$ using a 120-site box, retaining the original upper bound $0.224147034$. It avoids the newer binary64-dependent lower certificate. This reference calculation predates our comparison with the two external proposals. Hübner #398130 also uses direct-bond growth in the integral. We claim no priority for that step.

## Run the incremental verification

Python 3.12, NumPy 2.0 or higher and g++ with C++17 and unsigned 128-bit support were used. Assertions must be enabled. The checked-in output files are for comparison.

~~~sh
python3 -I -B check.py | diff -u expected.txt -
python3 -I -B crosscheck_shell.py | diff -u crosscheck_shell.txt -
python3 -I -B alternative/check.py | diff -u alternative/expected.txt -
python3 -B alternative/test_transfer.py | diff -u alternative/test-output.txt -
~~~

The first command rebuilds the cylinder program in a temporary directory and checks every output mass. The second compares both shell fractions by a different modular enumeration. For full upstream replays run the separate procedures in [the manuscript](proof.md#reproduction-and-attribution) and [the alternative](alternative/README.md#reproduction). The upstream results and verification logs are included. All new calculations were developed with OpenAI Codex. This is a proposed refinement for mathematical review.
