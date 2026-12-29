# Generic absence of Maass cusp forms on finite covers unramified after filling and in finite-image unitary bundles with an ordinary cusp

**Qian Peng** (corresponding author, [qianpeng@student.unimelb.edu.au](mailto:qianpeng@student.unimelb.edu.au)) and **Peiwei Wu**  
December 29, 2026

Preprint v1.0.1

[Read the paper](main.pdf) · [LaTeX source](main.tex) · [Finite checks](verify.py) · [Citation](CITATION.cff)

## Which covers are included?

The metrics vary on a marked, connected, oriented, complete hyperbolic surface of finite area with genus $g$ and $p\ge 1$ punctures, without boundary or cone points. Genericity means that the exceptional set in the **base** Teichmüller space is meagre and locally Lebesgue null. All covers carry pullback metrics.

| Family | Conclusion |
| --- | --- |
| All finite covers that extend unramified over the filled surface | Generic simultaneous absence holds exactly outside $(g,p)=(0,3),(1,1)$. In those two types the identity cover has infinitely many cuspidal eigenvalues at every metric. |
| Finite-image unitary local systems with at least one cusp of identity holonomy | For $2g+p\ge 5$, one generic set works for all these systems at every energy, including $1/4$ and the small eigenvalues. The paper also treats scalar $(0,4)$ and systems with both cusps ordinary on $(1,2)$. |
| Arbitrary finite covers of the punctured surface | In each type one connected regular cover has infinitely many cuspidal eigenvalues for every metric. Its quotient group is cyclic of order $p$ for $p\ge2$ and quaternion of order eight for $p=1$. |

A cycle of length $d$ around a puncture gives local degree $d$ on filling. Section 11 identifies the mean of each lifted cusp with a separate coordinate of the permutation bundle. For $2g+p\ge5$, it suffices that **every** point above **one** base puncture have local degree one. Other punctures may have ramified lifts.

## What the cover theorem adds

The authors’ [earlier Theorem D, §17.2](https://doi.org/10.5281/zenodo.25704586) already proves simultaneous absence for finite-order characters trivial around the punctures and for all connected finite abelian covers unramified after filling, outside the same two exceptional types. Theorem A extends the cover result to nonabelian monodromy, which first occurs in genus two for covers unramified after filling. Section 1.3 contrasts a quaternion cover of the once-punctured genus-two surface with a quaternion cover of the five-punctured sphere ramified over four punctures. The latter illustrates the one-ordinary-cusp hypothesis of Theorem B.

## Guide to the argument

Sections 2–5 bound a persistent eigenvalue along a pinching family and remove the phase of the cusp means. Section 6 extracts independent changes of finitely many absolute Fourier frequencies. Sections 7–9 test the resulting boundary responses at a variable energy. Section 10 uses the first crossing from one component and the first return from a reflection-odd state on the other. Section 11 gives the topological reduction and counterexamples.

The two sectorial continuations and triangular Fourier variations appear in the authors’ scalar simplicity papers for [genus two, §5](https://doi.org/10.5281/zenodo.25704465) and [higher genus, §7.3, (27)–(29)](https://doi.org/10.5281/zenodo.25734479). Here the proof puts the shifted frequencies on a common rational lattice, computes the slope derivative at the double exponent and changes coordinates on the common zero set while the spectral root moves.

Section 12 revisits the comparisons in [§17.1 of the scalar paper](https://doi.org/10.5281/zenodo.25704586) and [§11.1 of the fixed-twist paper](https://github.com/zxcipo753/phillips-sarnak-real-analytic-arcs-cusp-dissolution). Gaussian smoothing of [Popov (2025)](https://doi.org/10.4213/im9649e), equation (3.8), agrees with (3.5) at the stated order only if $b_1=4$. On an open family of four-punctured spheres, $b_1\ge81/16>4$ while the discrete spectrum is generically finite. The proofs of Theorems A and B are independent of those counting formulas and of the earlier preprints.

## Reproduction

Run these commands from the directory containing the source. Tectonic builds the paper. The checks use Python 3.8 or later, the standard library, and no data files or network access.

```sh
tectonic main.tex
python3 verify.py
```

| Computation | Scope |
| --- | --- |
| Fourier differentiation and beta integrals | 95 order and parameter pairs for the derivative identity, including 90 positive-order pairs for the beta identity, all in rational arithmetic |
| Paired cyclic cancellation and three-cusp geometry | Group orders 1–128, 17,476 reduced words and 512 harmonics |
| Root-of-unity products | 600 cases for the first two grouped coefficients over the field with 2,521 elements |
| Trace response and first return | 75 matrix examples in dimensions 1–5, the extreme determinant coefficient and the invisible identity response |
| Covering relations | Cyclic examples for 2–100 punctures and the quaternion commutator using block matrices modulo 2,521 |
| Gamma factors and threshold slopes | Floating-point comparisons of 84 parity cases and six pairs of divided slopes against an independent Bessel integral |

The last row has no interval error bounds. The program tests finite instances of identities and reports a nonzero exit status on failure. The spectral theorem relies on the analytic arguments in the paper, including the uniform estimates, sectorial uniqueness, the dimension argument and generic rank tests.
