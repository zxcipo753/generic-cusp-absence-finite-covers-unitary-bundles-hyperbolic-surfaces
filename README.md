# Generic absence of Maass cusp forms on finite covers unramified after filling and in finite-image unitary bundles with an ordinary cusp

**Qian Peng** ([correspondence](mailto:qianpeng@student.unimelb.edu.au)) and **Peiwei Wu**  
**Version 1.2.0** · First released December 29, 2026 · Revised January 1, 2027

[Manuscript](main.tex) · [Finite checks](verify.py) · [Citation](CITATION.cff) · [Concept DOI](https://doi.org/10.5281/zenodo.25735166) · [CC BY 4.0](LICENSE)

Can a cover acquire cusp forms when the base has none? The answer depends on how the cover extends over the punctures. All metrics vary in the marked **base** Teichmüller space, and every cover carries the pullback metric. Generic absence excludes a meagre, locally Lebesgue-null set of base metrics at all energies, including the threshold $1/4$.

## Reading the manuscript

| Result | Scope and conclusion |
| --- | --- |
| **A. Finite covers** | Simultaneous absence on every finite cover unramified after filling holds generically except on the three-punctured sphere and once-punctured torus. In either exception the identity cover always has infinitely many cuspidal eigenvalues. |
| **B. Unitary bundles** | When $2g+p\ge5$, every fixed finite-dimensional unitary system with identity holonomy at one cusp has generic absence. One generic set works for all eligible finite-image systems and any prescribed countable family of other eligible systems. |
| **C. Orthogonal planes and three sheets** | For $2g+p\ge4$, a complexified orthogonal plane has generic absence exactly when each irreducible summand has a nonzero peripheral fixed vector somewhere. On one generic set, connected three-sheeted covers carry cusp forms exactly when every peripheral permutation is a three-cycle. |
| **D. Fixed probability** | A single Gaussian on log lengths and length twists assigns probability one to the positive cases above. Divided differences bound analytic sublevel sets. A Sylvester identity gives the total radiation of a cluster, and a separate rank test detects a surviving direction. |
| **E. Spheres without an ordinary cusp** | For $p\ge5$ and rank $r\ge2$, prescribe fixed-space dimensions $0\le d_j<r$ with at least one $d_j=0$ and $\sum_j d_j\ge r$. Absence holds for almost every metric–representation pair under the Gaussian times any smooth probability on the nonempty stratum of tuples with product identity. An individual fixed representation requires its own argument. |
| **F. Joint Weyl law** | For every fixed surface and system, the discrete spectrum and the positive-height scattering poles have a joint sharp-cutoff expansion through the linear term. The proof requires no separation of eigenvalues or resonances. |

Sections 2–10 prove the deformation and collar estimates. Section 11 gives the covering argument, the exact abelian criterion and the small-type cases. With an ordinary cusp on the four-punctured sphere, Theorem B includes sums of characters and systems with another cusp whose holonomy has no real eigenvalue. On the twice-punctured torus it applies with two ordinary cusps or with a nonseparating simple closed curve whose holonomy has no real eigenvalue. Section 12 treats orthogonal planes and finite dihedral monodromy.

When ramification is allowed, outside the two exceptional types the least regular degrees forcing infinitely many cuspidal eigenvalues for every base metric are 2 for even $p$, 3 for odd $p\ge3$ and 6 for $p=1$. In the last case a nonregular cover of degree 3 suffices. Outside the same two exceptions, a connected finite cover with abelian monodromy has generic absence exactly when each deck character is trivial at some puncture, which can vary with the character.

## What changed on January 1, 2027

Sections 13–15 prove Theorems D and E, including the passage from one diagonal system to each connected component by quasi-Hamiltonian convexity. The estimates for small widths hold on compact parameter sets and compact positive frequency intervals.

Section 16 counts all square-integrable eigenvalues up to $1/4+T^2$ in $N(T)$ and poles of the scattering determinant with real part below $1/2$ and imaginary part in $(0,T]$ in $R(T)$. With multiplicities, the formula is

$$
N(T)+R(T)=\frac{rV}{4\pi}T^2-\frac{q}{\pi}T\log T
+\frac{T}{\pi}\bigl(q(1-\log 2)-\log A-\log b\bigr)+O(T/\log T).
$$

Here $V$ is the area and $q=\sum_j d_j$ counts channels. The factor $A$ is the product of $|1-\omega|$ over all nontrivial peripheral eigenvalues with multiplicity. The number $b$ is the least denominator surviving cancellation in the determinant expansion. With no channels, $b=1$ and $R=0$. With no cusp forms, $N$ stays bounded and the same expansion holds for $R$ alone.

Section 17 gives the limits of these statements. Unrestricted Haar sampling on free generators almost surely removes all channels when $p\ge2$ or $r\ge2$. An irreducible $S_4$ system on the once-punctured torus has one channel and infinitely many embedded eigenvalues at every metric. In the cyclic examples the nontrivial deck sectors have zero Fermi coupling and $S_Y(s)=d^{1-2s}S_X(s)$. The degree-four tower gives finite-order detection in generic directions. A finite matrix model exhibits quartic radiation with different ranks.

Appendix A compares the two counting formulas in [Popov (2025)](https://doi.org/10.4213/im9649e). On an open family of four-punctured spheres the first denominator satisfies $b_1\ge81/16>4$, yet the discrete spectrum is generically finite.

## Files and verification

The manuscript is a self-contained LaTeX source with an embedded bibliography. The companion program uses Python 3.8 or later and only the standard library. Run it from this directory with

~~~sh
OMP_NUM_THREADS=1 python3 -I -B -W error ./verify.py
~~~

The program checks Fourier and beta identities, cyclic sums, cusp geometry, shifted frequencies, sector changes, return matrices, covering relations and orthogonal planes. It also checks the clock and shift, the one-channel action, the topology of the tower, three cyclic covers, the Weyl coefficients, finite radiation pencils and 5,934 diagonal angle constructions. It exits with nonzero status on failure.

The gamma and threshold tests use floating-point comparisons without interval bounds. The other checks use exact arithmetic. The analytic estimates and spectral conclusions are proved in the manuscript. The program does not compute the spectrum of a surface.
