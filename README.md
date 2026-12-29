# All-period contact reduction and measure zero of periodic trajectories for $C^2$ Euclidean billiards in dimensions three and higher

[Qian Peng](mailto:qianpeng@student.unimelb.edu.au) (corresponding author) and Peiwei Wu · December 29, 2026

[Archived article v1.0.0](https://doi.org/10.5281/zenodo.25740163) · [All versions on Zenodo](https://doi.org/10.5281/zenodo.25738844)

[Paper](main.pdf) · [LaTeX source](main.tex) · [Finite checks](verify.py)

The paper treats regular specular billiards on bounded Euclidean tables in dimensions $d\ge 3$. Every finite period $q\ge 2$ is allowed, including multiples of a smaller least period.

## Results and dependencies

**Theorem 1** converts a positive-measure family of returns on $C^2$ walls into an identity on all $2d-2$ oriented-line parameters in real formal hypersurface graphs, with strictly positive central action. It proves a contact identity at every cut of the reflection word, without bounds on the number or nullities of deficient pairs.

**Corollary 1** combines Theorem 1 with Theorem B (the formal path theorem, pp. 2–3) of Qian Peng and Peiwei Wu, [*Finite-Order Nondegeneracy and Measure-Zero Periodic Trajectories for Smooth Euclidean Billiards*](https://doi.org/10.5281/zenodo.25514663) ([source](https://github.com/zxcipo753/ivrii-conjecture-smooth-euclidean-billiards)). That preprint supplies the zero-action assertion. The corollary gives measure zero on the collision section and in the interior unit phase space. The paper makes no claim about general two-term Weyl asymptotics for rough boundaries.

The proofs of Theorems 1–4 are self-contained apart from classical results. Only Corollary 1 uses the formal path theorem.

- **Theorem 2** realizes the obstruction at a single infinitely flat regular return on a bounded connected smooth table in the same dimension and period.
- **Theorem 3** proves a sharp odd-period rank obstruction. For seven impacts, simultaneous deficiency of all seven distance-three pairs is a null pattern in dimension three. In every dimension at least four it occurs at a primitive orbit with identity first differential. This realization concerns only the first derivative.
- **Theorem 4** proves nullity with at most one unrestricted visit. All other visits lie on regular loci from a countable list of real irreducible algebraic hypersurfaces whose highest homogeneous parts are not divisible over the complex numbers by the squared Euclidean norm. Polynomial graph patches satisfy the condition.

## Reproduction

Run from the repository root with Tectonic and Python 3.8 or later.

```sh
tectonic main.tex
OMP_NUM_THREADS=1 python3 -B verify.py
```

The deterministic script uses only the Python standard library. Its nine groups test finite identities and examples. They do not prove the general theorems or check the companion proof.

- The **16,896 masks enumerated** by `rank_patterns` cover every assignment of deficient nonconsecutive pairs at periods six and seven. The table groups the masks satisfying each restriction by the minimum number of omissions over all starting cuts.
- The **83,506 crossing incidences** in `order_checks` count crossing pairs within bit assignments on two through five labels. One assignment can contribute several pairs.
- The **514 bit flips** in `switch_check` cover both initial bits in 256 parallel examples and one nonparallel example with explicit tangential vectors. These checks use the scalar identities from the proof.

| Period | Restriction on pairs two flights apart | Masks | Counts for 0, 1, 2, … omissions |
| --- | --- | ---: | --- |
| 6 | At least one has full rank | 504 | 1, 33, 239, 231 |
| 7 | All have full rank | 128 | 1, 14, 56, 56, 1 |

The other groups cover moving pencils, abstract tensors, shape matrices, twisted Jacobi recurrences, determinant signs and truncated lifts over a finite field.

Before rebuilding the PDF, run `shasum -a 256 -c SHA256SUMS.txt` to verify the source, PDF, script, README and citation file. The manifest excludes `.zenodo.json` and itself.
