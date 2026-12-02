# Focused numerical regression checks for the standalone CV implementation.
# From the repository root: Rscript cv/tests.R
# Or: source("cv/tests.R"); checks <- run_cv_tests()
# Base R only; does not rerun the simulation study or write result files.

.cv_tests_dir <- local({
  source_files <- unlist(lapply(sys.frames(), function(frame) frame$ofile))
  script_arg <- grep("^--file=", commandArgs(FALSE), value = TRUE)
  script_file <- if (length(source_files)) tail(source_files, 1L) else
    if (length(script_arg)) sub("^--file=", "", script_arg[1L]) else
      stop("Run this file with Rscript or source().")
  dirname(normalizePath(script_file, mustWork = TRUE))
})
source(file.path(.cv_tests_dir, "fEBA_cv.R"), local = TRUE)

run_cv_tests <- function() {
  results <- list()
  record <- function(name, error = 0, tolerance = 1e-10, details = "") {
    pass <- is.finite(error) && error <= tolerance
    results[[length(results) + 1L]] <<- data.frame(test = name, pass = pass,
                                                 max_error = error, tolerance = tolerance,
                                                 details = details, stringsAsFactors = FALSE)
    if (!pass) stop("FAILED: ", name, "; error=", format(error, digits = 16))
  }

  must_error <- function(expr) inherits(tryCatch(force(expr), error = identity), "error")

  # Deliberately independent, literal time-domain effective weights for eta.
  # This constructs length B*L weights, rather than sparse raw-DFT coefficients.
  literal_energy <- function(cache, b, q) {
    L <- cache$L
    tt <- seq.int(0L, L - 1L)
    atom <- function(r) exp(-2i * pi * r * tt / L) / sqrt(L)
    qbar <- (-q) %% L
    donors <- cvll_donors(cache, b, q)
    nD <- nrow(donors)
    answer <- numeric(cache$Kmax)
    owner <- cache$layout$indices[[b]]
    for (m in seq_len(cache$Kmax)) {
      w <- rep(0 + 0i, cache$layout$used_n)
      h0 <- sum(cache$H[, m]) / sqrt(L)
      h2 <- sum(cache$H[, m] * exp(-2i * pi * 2 * q * tt / L)) / sqrt(L)
      w[owner] <- cache$H[, m] * exp(-2i * pi * q * tt / L) - h0 * atom(q)
      if (qbar != q) w[owner] <- w[owner] - h2 * atom(qbar)
      for (j in seq_len(nD)) {
        id <- cache$layout$indices[[donors$block[j]]]
        r <- donors$q[j]
        if (qbar == q) {
          w[id] <- w[id] + h0 * (atom(r) + atom((-r) %% L)) / (2 * nD)
        } else {
          w[id] <- w[id] + (h0 * atom(r) + h2 * atom((-r) %% L)) / nD
        }
      }
      answer[m] <- sum(Mod(w)^2)
    }
    answer
  }

  set.seed(20261202)
  cases <- list(list(L = 64L, B = 3L, p = 3L),
                list(L = 65L, B = 3L, p = 3L),
                list(L = 64L, B = 2L, p = 1L),
                list(L = 65L, B = 1L, p = 3L))
  max_fast <- max_spec <- max_eta <- max_imag <- max_holdout <- 0
  n_folds_checked <- 0L
  for (case in cases) {
    X <- matrix(rnorm(case$L * case$B * case$p), case$L * case$B, case$p)
    cache <- cvll_prepare_blocks(X, case$B, 12L)
    qs <- unique(c(0L, 1L, 7L, max(cache$grid$positive_q),
                   if (case$L %% 2L == 0L) case$L / 2L else integer()))
    for (b in unique(c(1L, ceiling(case$B / 2), case$B))) {
      for (q in qs) {
        check <- cvll_check_fast_update(cache, b, q, K = 8L)
        max_fast <- max(max_fast, check$transform_error)
        max_spec <- max(max_spec, check$spectrum_error)
        max_imag <- max(max_imag, check$inverse_imaginary_error)
        max_eta <- max(max_eta, max(abs(cvll_pair_energy(cache, b, q) - literal_energy(cache, b, q))))
        n_folds_checked <- n_folds_checked + 1L
        if (q %in% cache$grid$positive_q) {
          # Change precisely the held-out pair; all training predictions must remain.
          delta <- seq_len(case$p) * (0.7 - 0.4i)
          wave <- 2 * Re(outer(exp(2i * pi * q * seq.int(0L, case$L - 1L) / case$L), delta)) / sqrt(case$L)
          changed <- X
          changed[cache$layout$indices[[b]], ] <- changed[cache$layout$indices[[b]], , drop = FALSE] + wave
          cache2 <- cvll_prepare_blocks(changed, case$B, 12L)
          f1 <- cvll_fold_prediction(cache, b, q, K = 8L)
          f2 <- cvll_fold_prediction(cache2, b, q, K = 8L)
          max_holdout <- max(max_holdout, max(Mod(f1$transforms - f2$transforms)))
        }
      }
    }
  }
  record("fast paired transforms versus literal inverse/retaper", max_fast, 1e-10,
         paste(n_folds_checked, "folds; odd/even, p=1/3, B=1/2/3, edges, DC/Nyquist"))
  record("fast spectra versus literal inverse/retaper", max_spec, 1e-10)
  record("paired inverse is real to roundoff", max_imag, 1e-10)
  record("sparse eta versus explicit full-time weights", max_eta, 1e-10)
  record("held-out pair perturbation leaves training transforms unchanged", max_holdout, 1e-10)

  # White-noise coefficient energy is an exact linear-algebra calibration, not a
  # claim about spectral bias for colored processes. Check the whole-mixture rule.
  set.seed(404)
  X <- matrix(rnorm(192L * 3L), 192L, 3L)
  cache <- cvll_prepare_blocks(X, 3L, 12L)
  fold <- cvll_fold_prediction(cache, 2L, 13L, K = 5L, energy_normalize = TRUE)
  record("mixture gain divides complete spectrum by mean eta", max(Mod(fold$spectrum - fold$spectrum_raw / mean(fold$eta_m[1:5]))), 1e-14)
  record("pair excluded from interpolation donors",
         if (any(fold$donors$q %in% c(13L, 51L))) 1 else 0, 0)
  record("donor validator rejects held-out coefficient",
         if (must_error(cvll_replacement(cache, 2L, 13L, data.frame(block = 2L, q = 13L)))) 0 else 1, 0)

  # The analytic scalar-normalization loss equals direct scoring of S/eta.
  parts_raw <- cvll_whittle_parts(fold$spectrum_raw, fold$target)
  parts_gain <- cvll_whittle_parts(fold$spectrum, fold$target)
  derived <- parts_raw$logdet - 3 * log(fold$eta) + fold$eta * parts_raw$trace
  record("gain-normalized score equals direct Hermitian scoring", abs(derived - parts_gain$loss), 1e-10)

  # Scaling every component by the same nonzero constant must shift all scores
  # equally and leave the selected pair unchanged, including the ridge definition.
  grid <- cvll_select_BK(X, c(1L, 2L, 3L), c(4L, 5L, 8L, 12L))
  record("primary default criterion is repaired unscaled loss", max(abs(grid$scores$score - grid$scores$score_raw)), 0)
  scale_error <- 0
  for (multiplier in c(0.003, -7.5)) {
    scaled <- cvll_select_BK(multiplier * X, c(1L, 2L, 3L), c(4L, 5L, 8L, 12L))
    scale_error <- max(scale_error,
                       abs(scaled$scores$score - grid$scores$score - 6 * log(abs(multiplier))),
                       abs(scaled$scores$score_raw - grid$scores$score_raw - 6 * log(abs(multiplier))))
    record(paste("selected B,K unchanged after multiplying X by", multiplier),
           if (identical(scaled$best[, c("B", "K")], grid$best[, c("B", "K")])) 0 else 1, 0)
  }
  record("all candidate losses have the correct common unit-scale shift", scale_error, 1e-8)
  S <- diag(c(2, 1e-14)) + 0i
  J <- c(0.2, 0.01i)
  p1 <- cvll_whittle_parts(S, J)
  p2 <- cvll_whittle_parts(1e-6 * S, 1e-3 * J)
  record("ridge is active in deliberately ill-conditioned example", if (p1$ridge > 0) 0 else 1, 0)
  record("relative ridge is homogeneous under unit change", abs(p1$ridge_relative - p2$ridge_relative), 1e-14)
  record("regularized loss has the correct unit-scale shift", abs(p2$loss - p1$loss - 4 * log(1e-3)), 1e-7)

  # Quadrature cross-spectrum information must influence a multivariate score.
  S_phase <- matrix(c(1, 0.6i, -0.6i, 1), 2L, 2L, byrow = TRUE)
  J_phase <- sqrt(2 * pi) * c(1, -1i)
  phase_good <- cvll_whittle_parts(S_phase, J_phase)$loss
  phase_bad <- cvll_whittle_parts(Conj(S_phase), J_phase)$loss
  record("full complex score distinguishes opposite cross-spectral phase", if (phase_good < phase_bad) 0 else 1, 0,
         paste("matching:", format(phase_good), "opposite:", format(phase_bad)))
  scalar_S <- matrix(0.7 + 0i, 1L, 1L)
  scalar_J <- 1.2 + 0.8i
  record("univariate score reduces to log(f)+I/f",
         abs(cvll_whittle_parts(scalar_S, scalar_J)$loss - (log(0.7) + Mod(scalar_J)^2 / (2 * pi * 0.7))), 1e-14)

  # Same final estimator on FFT and arbitrary-frequency DFT grids; Parseval
  # verifies the unit-energy taper normalization without statistical approximations.
  fit_fft <- cvll_fit_multitaper(X, 3L, 5L, frequency = "all")
  fit_dft <- cvll_fit_multitaper(X, 3L, 5L, omega = fit_fft$omega)
  record("final FFT estimator equals direct DFT at same frequencies", max(Mod(fit_fft$spectrum - fit_dft$spectrum)), 1e-10)
  parseval_error <- 0
  for (b in 1:3) {
    integrated <- matrix(0 + 0i, 3L, 3L)
    for (j in seq_along(fit_fft$omega)) integrated <- integrated + fit_fft$spectrum[, , b, j] * (2 * pi / fit_fft$L)
    xb <- X[fit_fft$layout$indices[[b]], , drop = FALSE]
    H <- cvll_sine_tapers(fit_fft$L, 5L)
    time_energy <- matrix(0, 3L, 3L)
    for (m in 1:5) time_energy <- time_energy + crossprod(xb * H[, m]) / 5
    parseval_error <- max(parseval_error, max(Mod(integrated - time_energy)))
  }
  record("final spectrum normalization satisfies exact Parseval identity", parseval_error, 1e-12)

  # Layout/feasibility are observable; no unreported loss of the last observations.
  tail <- cvll_block_layout(197L, 3L)
  record("equal-floor block tail is explicit", if (tail$used_n == 195L && tail$dropped_n == 2L && identical(tail$dropped_indices, 196:197)) 0 else 1, 0)
  record("error policy rejects a dropped tail", if (must_error(cvll_block_layout(197L, 3L, "error"))) 0 else 1, 0)
  infeasible <- cvll_select_BK(X, c(1L, 4L), c(2L, 4L, 30L))
  record("candidate constraints exclude small K, short L, or excessive K", if (!infeasible$scores$feasible[1L] && all(!infeasible$scores$feasible[infeasible$scores$B == 4L])) 0 else 1, 0)
  record("selected pair minimizes the stated score", abs(grid$best$score - min(grid$scores$score)), 0)

  # The finite-grid selector must explicitly report a nondivisible candidate.
  nondivisible <- cvll_select_BK(X, c(1L, 5L), c(4L, 8L),
                                 tail_policy = "error")
  record("selector marks nondivisible block counts infeasible",
         if (all(!nondivisible$scores$feasible[nondivisible$scores$B == 5L]) &&
             all(nondivisible$scores$reason[nondivisible$scores$B == 5L] ==
                 "B does not divide series length")) 0 else 1, 0)
  record("score grid omits self-conjugate endpoints",
         if (all(cache$grid$positive_q > 0L) &&
             !any(cache$grid$positive_q == cache$L / 2)) 0 else 1, 0)

  report <- do.call(rbind, results)
  print(report, row.names = FALSE, digits = 5)
  cat("\n", sum(report$pass), " focused checks passed.\n", sep = "")
  invisible(report)
}

if (sys.nframe() == 0L) run_cv_tests()
