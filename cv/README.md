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
`T = 1200, 2400, 4800, 9600`. A three-component process combines stationary
AR(2) components, orthogonal mixing, channel delays, and smooth amplitude
modulation on normalized time `u = t/T`. The same two-cycle time variation
is retained at every length. Full parameters, candidate grids, and seeds are
recorded in [results/design.txt](results/design.txt).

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
results needed for both figures. Regenerate the figures without fitting:

```sh
Rscript cv/plot_results.R cv/results cv/figures
```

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
