# Sharp Two-Term Weyl Laws for the No-Slip Stokes and Clamped Buckling Problems

**Peiwei Wu and Qian Peng**  
December 16, 2026; expanded December 25, 2026

[Manuscript](main.pdf) · [LaTeX source](main.tex) · [Finite checks](verify.py) · [License](LICENSE)

The [original public deposit](https://doi.org/10.5281/zenodo.25283919) contains the Stokes and buckling laws. The present manuscript also treats closed and co-closed forms and gives an exact comparison on balls. The deposit identifier refers to the original publication.

## Results

On a smooth bounded domain in $\mathbb R^d$, $d\ge2$, write $N_D(R)$ for the scalar Dirichlet count below frequency $R$. Count multiplicities throughout. With $\omega_j$ the volume of the unit $j$-ball, set

$$
A(R)=\frac{\omega_{d-1}^2|\partial\Omega|}{(2\pi)^{d-1}d\omega_d}R^{d-1}.
$$

Theorem 1.1 gives the following unsmoothed laws under Ivrii's nonperiodicity condition.

$$
\begin{aligned}
(d-1)N_D(R)-N_{\mathrm{St}}(R)&=A(R)+o(R^{d-1}),\\
N_D(R)-N_{\mathrm{buck}}(R)&=A(R)+o(R^{d-1}).
\end{aligned}
$$

The velocity has zero trace and unit viscosity. The buckling pencil has clamped boundary conditions and gradient mass. The same laws hold at inclusive cutoffs. Corollary 1.2 uses [Peng and Wu, Theorem A](https://doi.org/10.5281/zenodo.25514663) to remove the dynamical assumption. This gives the formula in [Buoso, Luzzini, Provenzano and Stubbe, Conjecture 1.2](https://doi.org/10.1063/5.0069529) for smooth bounded domains in dimensions $d\ge2$.

Theorem 1.3 treats the Dirichlet energy of $k$-forms with zero full trace, $1\le k<d$. The co-closed and closed constraints leave $\binom{d-1}{k}$ and $\binom{d-1}{k-1}$ Dirichlet copies, respectively. Each deficit is $\binom{d-2}{k-1} A(R)+o(R^{d-1})$. Sections 2–8 use [Ivrii's scalar law](https://doi.org/10.1007/BF01086550) and compute the boundary corrections by taking the Cayley transform before restricting polarizations.

Theorem 9.1 is independent of the general boundary analysis. On the unit ball in dimension $d\ge3$, the difference $(d-2)N_D+N_{\mathrm{buck}}-N_{\mathrm{St}}$ equals the Dirichlet count on the unit ball in dimension $d-2$ or that count minus one. This holds at every positive frequency for either common cutoff. Section 9 derives the [known angular sums](https://doi.org/10.5281/zenodo.25331946) by direct separation and identifies their second difference with a lower-dimensional count up to the sharp error of one.

## Build and verification

From this directory, with Tectonic and Python 3.8 or later, run

~~~sh
tectonic main.tex
python3 verify.py
~~~

The bibliography is in the TeX source. Tectonic may fetch packages on its first run. The verifier runs offline with the Python standard library. It checks rational instances of the reflection, pressure, elliptic sign, determinant and compression formulas and the gamma recurrence through $b_{35}$. Exterior multiplication and contraction on basis forms test both endpoint signs, the longitudinal projection and the full isometry for boundary dimensions 1 through 6. The ball checks compare the separate angular sums with the dimension shift at eleven strict cutoffs in each dimension from 3 through 10.

| Domain | Frequency | Dirichlet | Buckling | Stokes |
| --- | ---: | ---: | ---: | ---: |
| Unit disk | 500 | 62,257 | 61,940 | 61,940 |
| Unit three-ball | 300 | 1,886,758 | 1,864,505 | 3,751,074 |

Bessel signs use two consecutive truncations of the normalized power series over one positive integer denominator. Interlacing converts parity into radial counts. At $R=32,64,128$ the script also separates roots of the physical channels on a mesh of width at most three and bisects 25 times. It bounds the sum of $(1-k^2/R^2)^2$ for $k<R$ by rational endpoints. For coefficients $A,B$ in degrees $d,d-1$, the displayed estimates of $B$ use floating-point normalization after subtracting $A c_d R^d$ and dividing by $c_{d-1}R^{d-1}$, with $c_j=8/((j+2)(j+4))$.

The proofs in the manuscript are analytic. A separate Lean 4 development checks a conditional implication for the two counts in Theorem 1.1. It takes geometric and spectral data, the scalar law, numerical response identities, index bounds and a fixed-band trace estimate as inputs. Its independent geometric results include planar isodiametry and the normalized area of the unit two-sphere. The development does not construct the PDE operators and packets, remove nonperiodicity, or cover the exact half-weight identity, Theorem 1.3 or Theorem 9.1. No Lean files or external certificates are required to build or use this manuscript.

## Author Contributions and Use of AI

Peiwei Wu and Qian Peng conceived the research program, shaped the mathematical framework and proof strategy, and take responsibility for the content of the paper. AI assistants (Antigravity and Codex) contributed to proof exploration, verification scripting, Lean 4 formalization, and manuscript drafting.
