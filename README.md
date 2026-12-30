# Generic absence of Maass cusp forms on finite covers unramified after filling and in finite-image unitary bundles with an ordinary cusp

**Qian Peng** (corresponding author, [qianpeng@student.unimelb.edu.au](mailto:qianpeng@student.unimelb.edu.au)) and **Peiwei Wu**  
December 29, 2026

**Unreleased source revision 1.1.0** · [Current manuscript](main.tex) · [Finite checks](verify.py) · [Citation](CITATION.cff)

The first-release date is retained. The [published PDF of v1.0.1](https://zenodo.org/records/25736470/files/main.pdf) predates this source revision. Any copy of that PDF accompanying the sources is for reference. The revision extends the bundle theorem to fixed systems of infinite image, treats additional cases on the four-punctured sphere and twice-punctured torus, and gives exact criteria for orthogonal planes, three-sheeted covers and abelian monodromy.

## Which covers are included?

The metrics vary on a marked, connected, oriented, complete hyperbolic surface of finite area with genus $g$ and $p\ge 1$ punctures, without boundary or cone points. Genericity means that the exceptional set in the **base** Teichmüller space is meagre and locally Lebesgue null. All covers carry pullback metrics.

| Family | Conclusion |
| --- | --- |
| All finite covers that extend unramified over the filled surface | Generic simultaneous absence holds exactly outside $(g,p)=(0,3),(1,1)$. In those two types the identity cover has infinitely many cuspidal eigenvalues at every metric. |
| Finite-dimensional unitary systems with at least one ordinary cusp (identity holonomy on the whole fiber) | For $2g+p\ge5$, generic absence holds at every energy, including $1/4$ and below. One generic set works for all finite-image systems and any prescribed countable family of other eligible systems. For a single infinite-image system the exceptional set may depend on it. |
| Small types, still with at least one ordinary cusp | On $(0,4)$ the same result holds for sums of characters or when another cusp has holonomy without real eigenvalues. On $(1,2)$ it holds if both cusps are ordinary or some nonseparating simple closed curve has holonomy without real eigenvalues. |
| Connected finite covers with abelian monodromy outside the two exceptional types | Generic absence holds exactly when every deck character is trivial at some puncture. The puncture can depend on the character. Otherwise there are infinitely many cuspidal eigenvalues for every base metric. |
| Fixed real orthogonal planes, complexified, for $2g+p\ge4$ | Generic absence holds exactly when each complex irreducible summand has a nonzero fixed vector at some cusp. |
| Connected three-sheeted covers for $2g+p\ge4$ | On one generic set of metrics, precisely the covers with a three-cycle at every puncture carry cusp forms. They have infinitely many cuspidal eigenvalues for every base metric. |
| Covers allowing ramification | Outside the two exceptional types the least degree of a connected regular cover with infinitely many cuspidal eigenvalues at every metric is 2 for even $p$, 3 for odd $p\ge3$, and 6 for $p=1$. Dropping regularity lowers the last degree to 3. |

A cycle of length $d$ around a puncture gives local degree $d$ on filling. Section 11 identifies the mean of each lifted cusp with a separate coordinate of the permutation bundle. For $2g+p\ge5$, it suffices that **every** point above **one** base puncture have local degree one. Other punctures may have ramified lifts.

## What the cover theorem adds

The authors’ [earlier Theorem D, §17.2](https://doi.org/10.5281/zenodo.25704586) already proves simultaneous absence for finite-order characters trivial around the punctures and for all connected finite abelian covers unramified after filling, outside the same two exceptional types. Theorem A extends the cover result to nonabelian monodromy, which first occurs in genus two for covers unramified after filling. Section 1.3 contrasts a quaternion cover of the once-punctured genus-two surface with a quaternion cover of the five-punctured sphere ramified over four punctures. The latter illustrates the one-ordinary-cusp hypothesis of Theorem B.

## Guide to the argument

Sections 2–5 bound a persistent eigenvalue along a pinching family and remove the phase of the cusp means. Section 6 extracts independent changes of finitely many absolute Fourier frequencies. Sections 7–9 test the resulting boundary responses at a variable energy. Section 10 uses the first crossing from one component and the first return from a reflection-odd state on the other. Section 11 gives the topological reduction and counterexamples.

The two sectorial continuations and triangular Fourier variations appear in the authors’ scalar simplicity papers for [genus two, §5](https://doi.org/10.5281/zenodo.25704465) and [higher genus, §7.3, (27)–(29)](https://doi.org/10.5281/zenodo.25734479). Here successive frequency gaps are written as nonnegative integer combinations of rationally independent positive numbers. This separates the exponential rates even for irrational shifts. Repeating a sector change extracts the mixed derivatives, and a change of coordinates lets the spectral root move while the slopes are prescribed.

Section 12 proves Theorem C using a single fixed line at a cusp. When the shortest return cancels, the next label suffices. On the four-punctured sphere, projection to the even part handles coincident roots on the two pairs of pants. The same criterion on irreducible summands applies to every finite dihedral group. Appendix A revisits the comparisons in [§17.1 of the scalar paper](https://doi.org/10.5281/zenodo.25704586) and [§11.1 of the fixed-twist paper](https://github.com/zxcipo753/phillips-sarnak-real-analytic-arcs-cusp-dissolution). Gaussian smoothing of [Popov (2025)](https://doi.org/10.4213/im9649e), equation (3.8), agrees with (3.5) at the stated order only if $b_1=4$. On an open family of four-punctured spheres, $b_1\ge81/16>4$ while the discrete spectrum is generically finite. The proofs of Theorems A–C are independent of those counting formulas and of the earlier preprints.

## Reproduction

The source is a single LaTeX file with an embedded bibliography. To typeset it and run the companion checks, use the commands below in the source directory. The checks use Python 3.8 or later, the standard library, and no data files or network access.

```sh
tectonic main.tex
python3 verify.py
```

| Computation | Scope |
| --- | --- |
| Fourier differentiation and beta integrals | 95 order and parameter pairs for the derivative identity, including 90 positive-order pairs for the beta identity, all in rational arithmetic |
| Paired cyclic cancellation and three-cusp geometry | Group orders 1–128, 17,476 reduced words and 512 harmonics |
| Irrational shifts | 64 frequencies and 4,096 ordered products in exact quadratic coordinates |
| Sector changes | 216 coefficients extracted by interpolation in the repetition count, plus 600 root-of-unity product tests of the divisor formula over the field with 2,521 elements |
| Trace response and first return | 75 matrix examples in dimensions 1–5, the extreme determinant coefficient and the invisible identity response |
| Covering relations | Klein four and cyclic examples, the three-letter permutation action, and the quaternion commutator using block matrices modulo 2,521 |
| Orthogonal planes | Half-turn and label-eight representatives in rational arithmetic, 512 reflection indices and 513 rotation indices at shift $1/3$ |
| Gamma factors and threshold slopes | Floating-point comparisons of 84 parity cases and six pairs of divided slopes against an independent Bessel integral |

The last row has no interval error bounds. The program tests finite instances of identities and reports a nonzero exit status on failure. The spectral theorem relies on the analytic arguments in the paper, including the uniform estimates, sectorial uniqueness, the dimension argument and generic rank tests.
