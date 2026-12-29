# Periodic trajectory nullity and sharp two-term Dirichlet and Neumann Weyl laws for $C^2$ Euclidean billiards in dimensions $d \ge 3$

[Qian Peng](mailto:qianpeng@student.unimelb.edu.au) (corresponding author) and Peiwei Wu · December 29, 2026 · **v2.0.0**

[Manuscript](main.pdf) · [LaTeX source](main.tex) · [Finite checks](verify.py) · [Zenodo series DOI](https://doi.org/10.5281/zenodo.25738844)

For a bounded Euclidean domain in dimension $d\ge3$ with $C^2$ boundary, the union of regular periodic trajectories has zero section measure and zero interior phase volume. The same conclusion and both counting laws below hold for a bounded Lipschitz domain whose boundary has relatively open $C^{1,1}$ neighborhoods outside a surface-null set.

Let $N_B(R)$ count eigenvalues at most $R^2$ with multiplicities, for $B=D$ (Dirichlet) or $B=N$ (Neumann). With $c_j=|\mathbb B^j|/(2\pi)^j$,

$$
N_B(R)=c_d|\Omega|R^d+\epsilon_B\frac{c_{d-1}}4|\partial\Omega|R^{d-1}+o(R^{d-1}),
\qquad \epsilon_D=-1,\quad\epsilon_N=1.
$$

The strict cutoff has the same expansion. Measurable agreement with countably many $C^2$ graphs alone gives the dynamical conclusion in §25. The local spectral proof uses open regular neighborhoods. The planar pure $C^2$ case, general $C^{1,\alpha}$ walls with $0<\alpha<1$, arbitrary Lipschitz walls and curved manifolds are outside the scope of the proof.

## Reading guide

- **§§0–8** give the comparison with previous results and the measured contact reduction for every starting cut. Equations (28)–(30) control the full image of terminal shape variations using coefficient derivations. The construction allows nonzero signed flights and retains the central two-jets.
- **§§9–18** prove the formal zero-action obstruction inside the paper. The one-marked-root lemma in §17.1 requires a refinement over the original tower. Section 17.4 explains the two different bases for descent at a repeated cubic. Positive flights force positive action, ruling out a positive-measure family of physical returns.
- **§§19–25** compute the collar contribution, propagate one filtered packet through a doubled Lipschitz chart in (81)–(82), remove smoothing and extend the proof to the stated Lipschitz class.
- **Appendices A–C** give the smooth realization, the sharp odd-cycle rank obstruction and a direct proof for one unrestricted visit among algebraic patches satisfying a condition at infinity.

## Earlier results and titles

The contact theorem and [formal path Theorem B](https://doi.org/10.5281/zenodo.25514663) already yield periodic nullity for $C^2$ walls in the stated dimensions. On open $C^{1,1}$ patches, Whitney restriction supplies the comparison graphs and differentiability of the slope gives the required expansion in quadratic mean. The earlier word argument therefore also supplies the nullity needed for [rough-wall Theorem 2](https://doi.org/10.5281/zenodo.25670360), or for Theorem 3 in either the [matched-contact paper](https://doi.org/10.5281/zenodo.25691594) or the [averaged-reflection paper](https://doi.org/10.5281/zenodo.25699131). Section 0 spells out this overlap. The present treatment proves the implications together without using any of those preprints as a theorem premise.

The two earlier deposits appeared under the following titles. Both treated $d\ge3$.

- [10.5281/zenodo.25738845](https://doi.org/10.5281/zenodo.25738845) — *All-period contact reduction and measure zero of periodic trajectories for $C^2$ Euclidean billiards in all dimensions*
- [10.5281/zenodo.25740163](https://doi.org/10.5281/zenodo.25740163) — *All-period contact reduction and measure zero of periodic trajectories for $C^2$ Euclidean billiards in dimensions three and higher*

## Reproduction and scope

Run from the repository root with Python 3.8 or later and Tectonic. Verify the distributed files before rebuilding the PDF. The manifest excludes itself, Git metadata and the deposit metadata.

~~~sh
shasum -a 256 -c SHA256SUMS.txt
OMP_NUM_THREADS=1 python3 -B verify.py
tectonic main.tex
~~~

The script uses only the Python standard library. It checks finite identities and examples. It cannot certify the measure arguments, the field or specialization proofs, propagation or an asymptotic limit.

| Test family | What is checked |
| --- | --- |
| Optical variations | Moving pencils, paired errors and a shortest deficient interval, including the five proper determinants |
| Contact identities | Abstract tensors, shape projections, angular derivatives and the flip identities **after** substituting the endpoint scaling |
| Order | 28,968 assignments with crossings and 83,506 crossing incidences, two different counts on two through five labels |
| Rank patterns | All binary deficiency graphs for periods 3 through 8 with adjacent pairs full, plus the restricted histograms for periods 6 and 7 |
| Formal paths | Plane branches, small-degree discriminants, quadric transport, signed returns, frame identities and the signed-permutation example in §17.1 |
| Appendices | Twisted Jacobi recurrences, determinant signs and truncated lifts over a finite field |
| Cube of side $\pi$ | Exact integer counts at $R=64,128,256,512$ and a numerical comparison of the normalized remainders with $\mp3\pi/8$ |

The period-eight graph test flags 168 of 1,048,576 configurations at the initial cut. Each has a safe recut. Section 6.3 proves the all-cuts theorem, including the original cut.
