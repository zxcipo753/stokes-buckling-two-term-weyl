# Sharp Two-Term Weyl Laws for the No-Slip Stokes and Clamped Buckling Problems

**Peiwei Wu and Qian Peng**  
December 16, 2026

[Read the paper](main.pdf) · [LaTeX source](main.tex) · [Finite checks](verify.py)

For a bounded smooth Euclidean domain in dimension $d\ge 2$, let $N_D(R)$ count scalar Dirichlet eigenvalues below $R^2$. Use the same cutoff for the unit-viscosity Stokes operator with zero velocity trace and for the clamped buckling pencil with gradient mass. All counts include multiplicity.

Under Ivrii’s nonperiodicity condition, Theorem 1.1 gives the same leading boundary deficit in both problems. With $a_j=\omega_j/(2\pi)^j$ and $b_d=\omega_{d-1}/(d\omega_d)$, where $\omega_j$ is the unit ball volume, the formulas are

$$
\begin{aligned}
(d-1)N_D(R)-N_{\mathrm{St}}(R)
  &=a_{d-1}|\partial\Omega|b_d R^{d-1}+o(R^{d-1}),\\
N_D(R)-N_{\mathrm{buck}}(R)
  &=a_{d-1}|\partial\Omega|b_d R^{d-1}+o(R^{d-1}).
\end{aligned}
$$

The results hold at every cutoff, with either a strict or an inclusive inequality. The proof compares three boundary indices. Their exact relation removes the need for a two-term law for differential forms. The only sharp counting theorem used is [Ivrii’s scalar Dirichlet theorem](https://doi.org/10.1007/BF01086550).

Corollary 1.2 applies Theorem A of the Peng–Wu preprint [Finite-Order Nondegeneracy and Measure-Zero Periodic Trajectories for Smooth Euclidean Billiards](https://doi.org/10.5281/zenodo.25235033) to remove the dynamical hypothesis. The all-domain conclusion uses this external result. The proof of Theorem 1.1 is independent of it.

## Build and verify

From the repository root, use Tectonic and Python 3.8 or later.

```sh
tectonic main.tex
python3 verify.py
```

Tectonic may download TeX packages on the first build. The verifier runs offline with the Python standard library. It checks rational instances of the reflection, pressure, elliptic sign, Cayley determinant and direct-sum identities, as well as the gamma recurrence through $b_{35}$.

The spectrum checks use interlacing and signs of consecutive truncations of the normalized Bessel series. Both truncations are evaluated over the same positive integer denominator. The following strict counts are checked with the physical multiplicities.

| Domain | Frequency cutoff | Buckling | Stokes |
| --- | ---: | ---: | ---: |
| Unit disk | 500 | 61,940 | 61,940 |
| Unit three-ball | 300 | 1,864,505 | 3,751,074 |

At $R=32,64,128$ a second calculation brackets each physical radial zero on a mesh of width at most three followed by 25 bisections. The script checks these counts against interlacing and encloses the sum of $(1-k^2/R^2)^2$ over frequencies $k<R$. For a count with coefficients $A,B$ in degrees $d,d-1$, it subtracts $A c_d R^d$ from the weighted sum and divides by $c_{d-1}R^{d-1}$, where $c_j=8/((j+2)(j+4))$. The printed estimates of $B$ use floating-point normalization. The finite tests check signs, multiplicities and scales. The sharp remainder and the billiard argument are proved analytically in the paper.

## Author Contributions and Use of AI

Peiwei Wu and Qian Peng conceived the research program, shaped the mathematical framework and proof strategy, and take responsibility for the content of the paper. An AI assistant (Antigravity) contributed to proof exploration, verification scripting, and manuscript drafting.
