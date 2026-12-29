# Finite critical susceptibility to anisotropy in the 3D Ising model

Proposed partial contribution to [Physics Commons PC-627, 3D Ising B6](https://openrsi.foundation/openrsi-physics/ising-3d/B6/).

[Proof (Markdown)](proof.md) · [Proof (PDF)](proof.pdf) · [Exact checks](verify.py) · [Expected output](checks.txt) · [Research record](log.md)

For any zero-sum variation $u$ of the three directional couplings, the isotropic pressure curvature below criticality approaches $\kappa_c|u|^2$ with $0<\kappa_c<\infty$. Here $\kappa_c$ is the absolutely convergent critical covariance sum of the directional bond-energy contrast, normalized by $|u|^2$. At fixed isotropic coupling the marginal information in a cube of side $2s+1$ equals the volume times the bulk response up to a uniform $O(|u|^2s^2)$ error. At criticality this information is defined by finite perturbation windows or by the subcritical limit.

The proof does not assume a continuum limit or a value of the specific-heat exponent. It leaves the dependence of critical exponents on fixed anisotropic coupling ratios open.

## Reproduction

Use Python 3.9 or newer with the standard library.

~~~sh
python3 -I -B verify.py
python3 -I -B -OO verify.py | diff -u checks.txt -
~~~

The tests check finite algebra and conventions. The main estimates require mathematical review. To rebuild the PDF, use Pandoc and pdfLaTeX with the packages in [paper.tex](typeset/paper.tex) and run the following from this directory.

~~~sh
bash typeset/render.sh
~~~
