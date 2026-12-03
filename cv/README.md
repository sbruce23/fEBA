# Selecting time blocks and tapers by cross-validation

This directory implements the frequency-domain cross-validation approach in
Section S.7 of the supplementary material for Bagchi and Bruce,
*Adaptive Frequency Band Learning of Nonstationary Functional Time Series:
An Application to High-Dimensional EEG Signals* (*Annals of Applied
Statistics*, accepted 2026). It adds validation of the CV implementation
using a separate simulation study completed in December 2026.

The selector chooses the number of nonoverlapping time blocks, **B**, and the
number of sine tapers, **K**, for local spectral estimation. Block length is
**N = T/B** (called `L` in the returned objects), and the sine-taper bandwidth
is **(K + 1)/(N + 1)** cycles per observation. These scripts run independently
of the existing fEBA C++ package; integration with its band-search procedure
is outside this example.

## Quick start

The CV scripts require only base R and were checked with R 4.5.0. Run these
commands from the repository root:

```sh
Rscript cv/example.R
Rscript cv/tests.R
```

Or run the example in R:

```r
source("cv/example.R")
example <- run_cv_example()
```

The small example uses the first prespecified validation dataset at T = 1200
and prints the selected block count, block length, taper count, and bandwidth. For your own data:

```r
source("cv/fEBA_cv.R")

# X_cv: a finite, mean-zero, real matrix, time in rows and components in columns.
# Here T must be divisible by each candidate B.
cv <- cvll_select_BK(
  X_cv,
  B_grid = c(4L, 8L, 12L, 16L),
  K_grid = c(5L, 8L, 12L, 16L, 24L),
  energy_normalize = FALSE,
  tail_policy = "error"
)
cv$best                         # selected B, K, L, and score
cv$scores                       # all candidates and feasibility diagnostics
```

For functional observations, supply a prespecified finite representation,
such as basis coefficients or selected evaluation points, as in S.7. Keep
the same representation across candidates. The matrix likelihood requires
a manageable component dimension: the default minimum taper count is
`ncol(X_cv) + 1`. The code does not automatically detrend, standardize, or
estimate a data-dependent basis. Prepare the mean structure explicitly.

## How the criterion works

For each feasible pair `(B, K)`:

1. Divide the series into B blocks and compute their untapered Fourier
   transforms. At each scored frequency, form the raw single-taper
   periodogram matrix I from the untapered transform.
2. Hold out a Fourier coefficient together with its conjugate-frequency
   partner. Replace the pair using adjacent signed frequency bins in the
   current and neighboring blocks, excluding the held-out pair itself.
3. Apply K orthonormal sine tapers to the resulting block pseudo-data and
   compute its spectral matrix S at the held-out frequency.
4. Evaluate the multivariate Whittle negative log likelihood, up to
   candidate-independent constants:

   ```math
   \ell = \log\det S + \mathrm{tr}(S^{-1}I).
   ```

5. Average over the scored block-frequency locations and select the pair
   with the **smallest** score.

The selected full-data estimate can be obtained with
`cvll_fit_multitaper(X_cv, cv$best$B, cv$best$K)`. This returns the standalone
CV module's estimator, with dimensions component by component by block by
frequency.

The implementation scores positive interior frequencies, excluding DC and
Nyquist, and uses blocks `b-1, b, b+1` in the interpolation neighborhood.
Both members of the conjugate pair are replaced to remove their direct
contribution. Complex Hermitian cross-spectra are retained throughout.
The target and predictor use the same `1/(2*pi)` spectral scaling. Frequencies
are cycles per observation, while this retained angular-density convention
gives white noise with covariance V the spectral matrix `V/(2*pi)`; multiply
by `2*pi` for density per cycle. The score has no additional division by
`2*K`. The primary procedure uses
`energy_normalize = FALSE`. A numerical eigenvalue safeguard is relative to
the spectral scale, and its use is reported in `cv$scores`.

The default feasibility checks require `N > 50`, `K < N^0.7`, and enough
tapers for the supplied component dimension. These are practical search
restrictions. For comparable candidates, the examples require every B to
divide T, so each candidate uses all observations. The
`logdet + trace` expression and minimization are already specified correctly
in S.7; these implementation details do not require reversing its criterion.

## Additional simulation validation

The study uses 50 paired seeds, `51001:51050`, at lengths
`T = 1200, 2400, 4800, 9600`. The process below is the design for this
additional validation study. Full parameters, candidate grids, and seeds
are recorded in [results/design.txt](results/design.txt).

### Simulated time-series process

Three independent Gaussian AR(2) components provide spectral concentration
near 0.08, 0.20, and 0.34 cycles per observation. For latent component
$\ell=1,2,3$,

```math
Z_{\ell,t}
= \phi_{1\ell}Z_{\ell,t-1}
+ \phi_{2\ell}Z_{\ell,t-2}
+ \sigma_\ell\varepsilon_{\ell,t},
\qquad \varepsilon_{\ell,t}\sim N(0,1),
```

with innovations independent over components and time. The coefficients are
$\phi_{1\ell}=2r_\ell\cos(2\pi\nu_\ell)$ and
$\phi_{2\ell}=-r_\ell^2$, with pole frequencies
$\nu=(0.08,0.20,0.34)$ and radii $r=(0.88,0.90,0.86)$. The innovation
variances give each latent process unit stationary variance. The simulator
starts at zero and discards a 1,000-observation burn-in.

The three observed channels are formed by mixing these components, applying
channel delays $d=(0,1,2)$, and then modulating their amplitudes:

```math
X_{j,t,T}
= a_j(t/T)\sum_{\ell=1}^{3}M_{j\ell}Z_{\ell,t-d_j},
\qquad
a_j(u)=\exp\{0.55\sin(4\pi u+2\pi(j-1)/3)\},
```

where $u=t/T$ is normalized time and the orthogonal mixing matrix is

```math
M=\begin{bmatrix}
1/\sqrt{3} & 1/\sqrt{3} & 1/\sqrt{3}\\
1/\sqrt{2} & 0 & -1/\sqrt{2}\\
1/\sqrt{6} & -2/\sqrt{6} & 1/\sqrt{6}
\end{bmatrix}.
```

Mixing creates dependence between channels; the delays produce nonzero
imaginary cross-spectra. Amplitude modulation produces two cycles of time
variation on $0<u\leq1$, with different phases across channels. This same
normalized-time pattern is retained as T increases.

For each seed, the stationary mixed and delayed series is generated once
at length 9,600. Shorter lengths use prefixes of that realization, with
amplitudes evaluated again at $u=t/T$. Thus replicates are paired across
lengths. The complete generator is in [simulation.R](simulation.R).

<details>
<summary>Innovation variances and the known spectral matrix</summary>

The innovation variance for latent component $\ell$ is

```math
\sigma_\ell^2=
\frac{(1+\phi_{2\ell})
[(1-\phi_{2\ell})^2-\phi_{1\ell}^2]}
{1-\phi_{2\ell}}.
```

Its stationary spectrum is

```math
g_\ell(\omega)=
\frac{\sigma_\ell^2}
{2\pi\left|
1-\phi_{1\ell}e^{-2\pi i\omega}
-\phi_{2\ell}e^{-4\pi i\omega}
\right|^2},
```

so the known time-varying spectral entries are

```math
F_{jk}(u,\omega)
=a_j(u)a_k(u)e^{-2\pi i\omega(d_j-d_k)}
\sum_{\ell=1}^{3}M_{j\ell}M_{k\ell}g_\ell(\omega).
```

Frequencies are in cycles per observation. These formulas retain the same
`1/(2*pi)` normalization as the estimator. The sign of the phase agrees
with the estimator's Fourier cross-product $J_j\overline{J_k}$.

Magnitude-squared coherence is

```math
C_{jk}(u,\omega)=
\frac{|F_{jk}(u,\omega)|^2}
{F_{jj}(u,\omega)F_{kk}(u,\omega)}.
```

The positive amplitude factors cancel from this ratio, and the delay phase
has unit modulus. Consequently, true coherence varies with frequency but
is constant in time in this design. The power and the real and imaginary
cross-spectral components still vary with time.

</details>

### Assessment against known truth

CV uses data only. Assessment compares each full-data candidate with the
known complex spectral matrix on the same **384 by 192** midpoint grid in
normalized time and positive frequency. The assessment loss averages

```math
d(F,G) = \log\det G + \mathrm{tr}(G^{-1}F) - \log\det F - p.
```

The **replication-specific oracle** minimizes this loss separately for each
dataset. The **empirical best fixed pair** minimizes mean loss across the
50 datasets; it estimates a population optimum and has Monte Carlo
uncertainty. The common truth grid is used only for assessment. CV uses
the Fourier frequencies associated with each candidate block length.

### True and CV-estimated time-varying spectra

The figures use the **first prespecified replicate, seed 51001**, at two
series lengths. Each figure compares the common analytic truth (left) with
the full-data fits chosen by **data-only CV** at T = 2,400 (middle) and
T = 9,600 (right).

| Series length T | CV-selected B | CV-selected K | Block length N = T/B |
|---:|---:|---:|---:|
| 2,400 | 12 | 16 | 200 |
| 9,600 | 24 | 32 | 400 |

The display uses a common **384 by 256** midpoint grid in normalized time
and positive frequency. This is separate from the **384 by 192** grid used
for the numerical assessment loss. The fitted spectra are evaluated
directly at the display frequencies and are constant within the selected
time blocks, which accounts for their vertical boundaries. Within each
row, truth and both estimates use the same color limits, covering the full
range of values.

**Power spectra.** Rows show $F_{11}$, $F_{22}$, and $F_{33}$ on logarithmic
color scales. These panels show the shared oscillatory structure and the
different timing of amplitude changes across channels.

![True and CV-estimated power spectra for all three channels at T = 2400 and 9600](figures/spectra_power.png)

<details>
<summary>Real and imaginary cross-spectra, and coherence</summary>

**Real cross-spectra.** Rows show the real parts of $F_{12}$, $F_{13}$,
and $F_{23}$. The diverging color scales are centered at zero.

![True and CV-estimated real cross-spectra for channel pairs 12, 13, and 23](figures/spectra_cross_real.png)

**Imaginary cross-spectra.** Rows show the imaginary parts for the same
three channel pairs, using symmetric color limits around zero. The delays
generate phase differences between channels, giving nonzero imaginary
components. Together with the power and real cross-spectra, these panels
cover all unique entries of the Hermitian spectral matrix.

![True and CV-estimated imaginary cross-spectra for channel pairs 12, 13, and 23](figures/spectra_cross_imaginary.png)

**Magnitude-squared coherence.** Rows show $C_{12}$, $C_{13}$, and $C_{23}$
on the fixed scale from 0 to 1. True coherence is constant over time
because the channel amplitude factors cancel. Variation over time in the
estimated coherence reflects estimation error for this design.

![True and CV-estimated magnitude-squared coherence for channel pairs 12, 13, and 23](figures/spectra_coherence.png)

</details>

These single-replicate plots illustrate the fitted spectral components.
The selection distributions and loss summaries below assess performance
across all 50 replicates. [plot_spectra.R](plot_spectra.R) regenerates the
four figures; the selected settings and display-grid sizes are recorded in
[spectra_example_metadata.csv](figures/spectra_example_metadata.csv).

### Selection at a fixed series length

![Joint CV and oracle selections over the full block and taper grid](figures/joint_selection_distribution.png)

The top row shows CV selection frequencies; the bottom row shows
replication-specific oracle frequencies. Each nonzero cell gives a count
and percentage. A star marks the empirical best fixed pair. Hatched cells
are infeasible; unselected feasible cells remain visible.

| T | Empirical best fixed (B, K) | Most frequent CV (B, K) | Within 5% of oracle loss | Within 10% |
|---:|:---:|:---:|---:|---:|
| 1,200 | (12, 12) | (8, 16) | 30% | 88% |
| 2,400 | (16, 16) | (16, 16) | 70% | 90% |
| 4,800 | (24, 16) | (16, 24) | 64% | 96% |
| 9,600 | (24, 24) | (24, 32) | 90% | 94% |

The tolerance columns compare each CV fit with its own replication-specific
oracle. CV typically attains near-oracle loss in this design, even when it
selects a different integer pair. Three runs at T = 9600 have excess loss
between 18.9% and 21.8%; all runs are included. No numerical ridge safeguard
was activated for any feasible candidate in this study.

### Growth with series length

![Block and taper selection distributions as series length increases](figures/marginal_tuning_distributions.png)

Blue circles show CV frequencies, orange rings show oracle frequencies, and
circle area represents frequency. Blue bars show the CV median and
interquartile range. Stars show the empirical best fixed pair. These
marginal panels do not encode the association between B and K; the joint
figure above does.

The empirical best fixed pairs have block lengths `100, 150, 200, 400`,
with decreasing nominal bandwidth scale K/N. Both empirical best fixed and
CV-selected counts increase overall, with plateaus on the discrete grid. At T = 9600,
the alternative (32, 24) has mean loss only 0.43% above (24, 24), so the
estimated optimum is not clearly separated in B.

The paper's Assumption 1 requires T, B, and K to diverge, together with
`T/(B*K) -> infinity` and `T/K^2 -> infinity`. This finite experiment supports
the qualitative growth pattern; it does not establish asymptotic selection
rates or oracle efficiency. The practical candidate bounds alone do not
enforce the full asymptotic assumption.

These are additional results for **spectral tuning**, not a reproduction of
S.7's single TV-VAR(1) illustration or a validation of frequency-band
recovery after tuning. The paper's original simulations and EEG analysis
retain their stated settings.

## Reproduce the results

The small CSV files retain the selections, risks, and mean candidate
results needed for the two selection-distribution figures. Regenerate
those figures without fitting:

```sh
Rscript cv/plot_results.R cv/results cv/figures
```

Regenerate the four spectral-component figures using the first
prespecified seed and its saved CV choices. This recreates the paired data
and refits only the two illustrated spectra:

```sh
Rscript cv/plot_spectra.R cv/results cv/figures
```

To also rerun data-only CV for those two datasets and check that it recovers
the saved choices, add `true` as the final argument:

```sh
Rscript cv/plot_spectra.R cv/results cv/figures true
```

The spectral plotting script uses base R and writes PNG and PDF versions
of all four figures. Sourcing it defines its functions without generating
plots or rerunning selection.

Reproduce the full study from scratch, saving to a separate directory:

```sh
Rscript cv/simulation.R 50 cv/generated 1
Rscript cv/plot_results.R cv/generated cv/generated/figures
```

The simulation arguments are the number of paired replications, output
directory, and worker count. Replace `50` with `1` for a single-seed run,
or increase the final argument for parallel execution. Numerical results
may vary slightly across R/BLAS platforms. Sourcing the simulation file
defines its functions without running the study. Full trajectories and
per-candidate checkpoints are not required to regenerate these figures.

## References

- Bagchi, P., and Bruce, S. A. (accepted 2026). *Adaptive Frequency Band
  Learning of Nonstationary Functional Time Series: An Application to
  High-Dimensional EEG Signals*. Annals of Applied Statistics. Section 4.2
  and Supplementary Section S.7.
- Hurvich, C. M. (1985). Data-driven choice of a spectrum estimate: Extending
  the applicability of cross-validation methods. *JASA*, 80, 933-940.
  [doi:10.1080/01621459.1985.10478207](https://doi.org/10.1080/01621459.1985.10478207).
- Hurvich, C. M., and Beltrão, K. I. (1990). Cross-validatory choice of a
  spectrum estimate and its connections with AIC and other information
  criteria. *Journal of Time Series Analysis*, 11, 121-137.
  [doi:10.1111/j.1467-9892.1990.tb00046.x](https://doi.org/10.1111/j.1467-9892.1990.tb00046.x).
- Matsuda, Y., Yajima, Y., and Tong, H. (2006). Selecting models with
  different spectral density matrix structures by the cross-validated
  log likelihood criterion. *Bernoulli*, 12, 221-249.
  [doi:10.3150/bj/1145993973](https://doi.org/10.3150/bj/1145993973).
- Riedel, K. S., and Sidorenko, A. (1995). Minimum bias multiple taper
  spectral estimation. *IEEE Transactions on Signal Processing*, 43, 188-195.
  [doi:10.1109/78.365298](https://doi.org/10.1109/78.365298).

The Fourier holdout construction builds on Hurvich (1985); the spectral
likelihood and multivariate matrix formulations are developed in the CVLL
references above. Section S.7 adapts this basis to local blocks and joint
block/taper selection. The implementation details used here are stated
explicitly above.
