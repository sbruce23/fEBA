# Standalone block and taper selection by cross-validated likelihood.
# Base R only. Sourcing this file defines functions without running a search.
# Main entry points: cvll_select_BK() and cvll_fit_multitaper().
#
# Method: the local Fourier holdout construction in Bagchi and Bruce,
# "Adaptive Frequency Band Learning of Nonstationary Functional Time Series:
# An Application to High-Dimensional EEG Signals", Supplement S.7.
# Background:
# Hurvich (1985): https://doi.org/10.1080/01621459.1985.10478207
# Beltrao and Bloomfield (1987): https://doi.org/10.1111/j.1467-9892.1987.tb00418.x
# Hurvich and Beltrao (1990): https://doi.org/10.1111/j.1467-9892.1990.tb00046.x
# Matsuda, Yajima and Tong (2006): https://doi.org/10.3150/bj/1145993973
# Riedel and Sidorenko (1995): https://doi.org/10.1109/78.365298
#
# X is a finite real time-by-component matrix, assumed to have mean zero.
# Specify a fixed finite-dimensional representation before searching; this
# module does not detrend, standardize, select columns, or estimate a basis.
# Blocks are equal-length and nonoverlapping. Prefer tail_policy="error" with
# B dividing nrow(X); the optional "drop" policy reports trailing omissions.
# Default feasible candidates require L > 50, K >= p+1 and K < L^0.7.
#
# Frequencies are cycles/sample. The spectral convention retains 1/(2*pi):
# white-noise covariance V has spectrum V/(2*pi), and integrating over the
# cycle-frequency axis requires a factor 2*pi. Target and predictor use the
# same convention. This module is separate from the existing fEBAcpp package.
#
# Each holdout replaces a raw Fourier coefficient and its conjugate partner.
# Donors are adjacent signed-frequency bins in blocks b-1, b and b+1, clipped
# to valid indices without wrapping; both held-out bins are excluded. Including
# the current block is the implemented choice and also permits B=1. S.7 prints
# the narrower b-1,b+1 neighborhood. Only positive interior frequencies are
# scored; zero and even-length Nyquist endpoints are omitted.
#
# The primary criterion minimizes mean log(det(S)) + tr(solve(S) I), using
# full complex Hermitian matrices and no K-dependent divisor. A relative-scale
# ridge is applied only when necessary, and its use appears in the score table.
# energy_normalize=FALSE is the default used in the reported validation.
# The optional effective-energy sensitivity calculation is retained for
# reproducibility but is not part of the reported selector. It divides each
# complete holdout spectrum by its mean effective taper energy, rather than
# reweighting individual tapers.

cvll_as_matrix <- function(X) {
  if (is.vector(X) && is.numeric(X) && !is.complex(X)) X <- matrix(X, ncol = 1L)
  if (!is.matrix(X) || !is.numeric(X) || is.complex(X) ||
      nrow(X) < 2L || ncol(X) < 1L || any(!is.finite(X))) {
    stop("X must be a finite real numeric matrix (time x component), or vector.")
  }
  storage.mode(X) <- "double"
  X
}

cvll_integer_values <- function(x, name, minimum = 1L) {
  if (!is.numeric(x) || !length(x) || any(!is.finite(x)) ||
      any(x != floor(x)) || any(x < minimum) ||
      any(x > .Machine$integer.max)) {
    stop(name, " must contain finite integers >= ", minimum, ".")
  }
  as.integer(x)
}

cvll_sine_tapers <- function(L, K) {
  L <- cvll_integer_values(L, "L", 2L)
  K <- cvll_integer_values(K, "K")
  if (length(L) != 1L || length(K) != 1L || K > L) stop("Require scalar 1 <= K <= L.")
  outer(seq_len(L), seq_len(K), function(t, m) {
    sqrt(2 / (L + 1)) * sin(pi * t * m / (L + 1))
  })
}

cvll_frequency_grid <- function(L) {
  L <- cvll_integer_values(L, "L", 2L)
  if (length(L) != 1L) stop("L must be scalar.")
  q <- seq.int(0L, L - 1L)
  signed_q <- ifelse(q <= floor((L - 1L) / 2), q, q - L)
  positive_q <- if (L > 2L) seq_len(floor((L - 1L) / 2)) else integer()
  list(q = q, signed_q = signed_q, omega = signed_q / L,
       partner = (-q) %% L, centered_order = order(signed_q) - 1L,
       positive_q = as.integer(positive_q))
}

cvll_block_layout <- function(Tlen, B, tail_policy = c("drop", "error")) {
  tail_policy <- match.arg(tail_policy)
  Tlen <- cvll_integer_values(Tlen, "Tlen", 2L)
  B <- cvll_integer_values(B, "B")
  if (length(Tlen) != 1L || length(B) != 1L || B > Tlen) stop("Require scalar B <= Tlen.")
  L <- as.integer(floor(Tlen / B))
  used_n <- as.integer(B * L)
  dropped_n <- Tlen - used_n
  if (tail_policy == "error" && dropped_n > 0L) {
    stop("Tlen is not divisible by B; choose a divisible B or tail_policy='drop'.")
  }
  indices <- lapply(seq_len(B), function(b) seq.int((b - 1L) * L + 1L, b * L))
  list(B = B, L = L, Tlen = Tlen, used_n = used_n, dropped_n = dropped_n,
       dropped_indices = if (dropped_n) seq.int(used_n + 1L, Tlen) else integer(),
       indices = indices, u_b = vapply(indices, mean, numeric(1)) / Tlen,
       tail_policy = tail_policy)
}

cvll_prepare_blocks <- function(X, B, Kmax, min_block_length = 50L,
                                min_tapers = NULL,
                                tail_policy = c("drop", "error")) {
  X <- cvll_as_matrix(X)
  p <- ncol(X)
  if (is.null(min_tapers)) min_tapers <- p + 1L
  min_tapers <- cvll_integer_values(min_tapers, "min_tapers")
  min_block_length <- cvll_integer_values(min_block_length, "min_block_length", 0L)
  Kmax <- cvll_integer_values(Kmax, "Kmax")
  if (length(Kmax) != 1L || length(min_tapers) != 1L || length(min_block_length) != 1L) {
    stop("Kmax, min_tapers, and min_block_length must be scalar.")
  }
  layout <- cvll_block_layout(nrow(X), B, match.arg(tail_policy))
  L <- layout$L
  if (L <= min_block_length) stop("Block length must exceed min_block_length.")
  if (Kmax < min_tapers) stop("Kmax is below min_tapers (default p+1 for inverse risk).")
  if (Kmax >= L^0.7) stop("Require Kmax < L^0.7, as in the original candidate constraint.")
  H <- cvll_sine_tapers(L, Kmax)
  Hfft <- mvfft(H)
  blocks <- lapply(layout$indices, function(idx) {
    xb <- X[idx, , drop = FALSE]
    tapered <- array(0 + 0i, dim = c(L, p, Kmax))
    for (m in seq_len(Kmax)) tapered[, , m] <- mvfft(xb * H[, m])
    list(data = xb, raw = mvfft(xb) / sqrt(L), tapered = tapered)
  })
  structure(list(B = layout$B, L = L, p = p, Kmax = Kmax,
                 min_tapers = min_tapers, min_block_length = min_block_length,
                 layout = layout, grid = cvll_frequency_grid(L),
                 H = H, Hfft = Hfft, blocks = blocks), class = "cvll_cache")
}

cvll_donors <- function(cache, b, q) {
  if (!inherits(cache, "cvll_cache")) stop("cache must come from cvll_prepare_blocks().")
  b <- cvll_integer_values(b, "b")
  q <- cvll_integer_values(q, "q", 0L)
  if (length(b) != 1L || b > cache$B || length(q) != 1L || q >= cache$L) {
    stop("b or zero-based FFT frequency q is outside the cache.")
  }
  ord <- cache$grid$centered_order
  pos <- match(q, ord)
  neighbor_pos <- c(pos - 1L, pos + 1L)
  neighbor_pos <- neighbor_pos[neighbor_pos >= 1L & neighbor_pos <= cache$L]
  freq <- ord[neighbor_pos]
  freq <- freq[!(freq %in% c(q, (-q) %% cache$L))]
  block <- c(b - 1L, b, b + 1L)
  block <- block[block >= 1L & block <= cache$B]
  donors <- expand.grid(block = block, q = freq, KEEP.OUT.ATTRS = FALSE)
  rownames(donors) <- NULL
  if (!nrow(donors)) stop("No pair-free neighbors are available for this fold.")
  donors
}

cvll_replacement <- function(cache, b, q, donors = NULL) {
  if (is.null(donors)) donors <- cvll_donors(cache, b, q)
  if (any(donors$q %in% c(q, (-q) %% cache$L))) {
    stop("A donor contains a held-out frequency or its conjugate partner.")
  }
  a <- rep(0 + 0i, cache$p)
  for (j in seq_len(nrow(donors))) {
    a <- a + cache$blocks[[donors$block[j]]]$raw[donors$q[j] + 1L, ]
  }
  a <- a / nrow(donors)
  if ((-q) %% cache$L == q) a <- Re(a)
  a
}

# Effective coefficient energy, computed by sparse updates in the orthonormal
# raw-DFT basis. Repeated donor atoms (notably DC) are aggregated BEFORE norms.
# For real independent white noise, E[T_m^- T_m^{-*}] = eta_m * covariance.
cvll_pair_energy <- function(cache, b, q, donors = NULL) {
  if (is.null(donors)) donors <- cvll_donors(cache, b, q)
  L <- cache$L
  Kmax <- cache$Kmax
  qbar <- (-q) %% L
  if (any(donors$q %in% c(q, qbar))) stop("Energy calculation requires pair-free donors.")
  nD <- nrow(donors)
  h0 <- cache$Hfft[1L, ]
  h2 <- cache$Hfft[((2L * q) %% L) + 1L, ]
  cells <- unique(rbind(data.frame(block = donors$block, q = donors$q),
                        data.frame(block = donors$block, q = (-donors$q) %% L)))
  key <- paste(cells$block, cells$q, sep = ":")
  added <- matrix(0 + 0i, nrow(cells), Kmax)
  if (q == qbar) {
    # a is real: Re(J_r) = (J_r + J_{-r})/2.
    left <- right <- h0 / (2 * nD * sqrt(L))
    removed <- Mod(h0)^2 / L
  } else {
    left <- h0 / (nD * sqrt(L))
    right <- h2 / (nD * sqrt(L))
    removed <- (Mod(h0)^2 + Mod(h2)^2) / L
  }
  for (j in seq_len(nD)) {
    a <- match(paste(donors$block[j], donors$q[j], sep = ":"), key)
    z <- match(paste(donors$block[j], (-donors$q[j]) %% L, sep = ":"), key)
    added[a, ] <- added[a, ] + left
    added[z, ] <- added[z, ] + right
  }
  retained <- matrix(0 + 0i, nrow(cells), Kmax)
  own <- which(cells$block == b & !(cells$q %in% c(q, qbar)))
  for (j in own) retained[j, ] <- cache$Hfft[((q - cells$q[j]) %% L) + 1L, ] / sqrt(L)
  eta <- 1 - removed + colSums(Mod(added)^2 + 2 * Re(Conj(retained) * added))
  if (any(!is.finite(eta)) || any(eta < -1e-10)) stop("Invalid effective taper energy.")
  pmax(eta, 0)
}

# Return the tapered transforms at target q after the exact pair replacement.
# Fast formula: T_m^- = T_m + [delta H_m(0)+conj(delta)H_m(2q)]/sqrt(L).
# A self-conjugate bin uses the one-term version. The literal path is a reference
# implementation: replace both raw FFT entries, inverse transform, then retaper.
cvll_fold_transforms <- function(cache, b, q, method = c("fast", "literal"),
                                 donors = NULL) {
  method <- match.arg(method)
  if (is.null(donors)) donors <- cvll_donors(cache, b, q)
  a <- cvll_replacement(cache, b, q, donors)
  raw <- cache$blocks[[b]]$raw
  Jtarget <- as.vector(raw[q + 1L, ])
  qbar <- (-q) %% cache$L
  delta <- a - Jtarget
  Tbase <- matrix(cache$blocks[[b]]$tapered[q + 1L, , ],
                  nrow = cache$p, ncol = cache$Kmax)
  inverse_imaginary_error <- NA_real_
  if (method == "fast") {
    update <- outer(delta, cache$Hfft[1L, ])
    if (qbar != q) update <- update + outer(Conj(delta), cache$Hfft[((2L * q) %% cache$L) + 1L, ])
    Tloo <- Tbase + update / sqrt(cache$L)
  } else {
    Jnew <- raw
    Jnew[q + 1L, ] <- a
    if (qbar != q) Jnew[qbar + 1L, ] <- Conj(a)
    xnew <- mvfft(Jnew, inverse = TRUE) / sqrt(cache$L)
    inverse_imaginary_error <- max(abs(Im(xnew)))
    rel_imag <- inverse_imaginary_error / max(1, max(Mod(xnew)))
    if (rel_imag > 1e-10) stop("Pair replacement did not produce real pseudo-data.")
    # Re removes only verified roundoff here; neither spectral matrix is realified.
    xnew <- Re(xnew)
    Tloo <- matrix(0 + 0i, cache$p, cache$Kmax)
    for (m in seq_len(cache$Kmax)) Tloo[, m] <- mvfft(xnew * cache$H[, m])[q + 1L, ]
  }
  list(transforms = Tloo, target = Jtarget, replacement = a, donors = donors,
       inverse_imaginary_error = inverse_imaginary_error)
}

cvll_fold_prediction <- function(cache, b, q, K, energy_normalize = FALSE,
                                 method = c("fast", "literal")) {
  K <- cvll_integer_values(K, "K")
  if (length(K) != 1L || K > cache$Kmax) stop("Require scalar K <= cache$Kmax.")
  fold <- cvll_fold_transforms(cache, b, q, match.arg(method))
  eta_m <- cvll_pair_energy(cache, b, q, fold$donors)
  eta <- mean(eta_m[seq_len(K)])
  Z <- fold$transforms[, seq_len(K), drop = FALSE]
  raw_spectrum <- Z %*% Conj(t(Z)) / (2 * pi * K)
  if (!is.finite(eta) || eta <= 0) stop("Nonpositive energy in this fold.")
  fold$spectrum_raw <- raw_spectrum
  fold$spectrum <- if (energy_normalize) raw_spectrum / eta else raw_spectrum
  fold$eta <- eta
  fold$eta_m <- eta_m
  fold$K <- K
  fold$energy_normalize <- energy_normalize
  fold
}

# Whittle loss against I=J J*/(2*pi). Complex Hermitian eigen decomposition
# avoids a matrix inverse and keeps phase/quadrature information. An additive
# ridge is applied only when needed to attain ridge_rel * mean(diag(S)).
# The ridge and loss transform correctly under X -> c X, c != 0:
# every candidate loss shifts by 2*p*log(abs(c)); rankings are unchanged.
cvll_whittle_parts <- function(S, J, ridge_rel = 1e-8) {
  p <- length(J)
  if (!is.matrix(S) || any(dim(S) != c(p, p)) ||
      any(!is.finite(Re(S))) || any(!is.finite(Im(S))) ||
      any(!is.finite(Re(J))) || any(!is.finite(Im(J)))) stop("Invalid S or J.")
  if (length(ridge_rel) != 1L || !is.finite(ridge_rel) || ridge_rel < 0) {
    stop("ridge_rel must be one nonnegative number.")
  }
  S <- (S + Conj(t(S))) / 2
  scale <- mean(Re(diag(S)))
  invalid <- function(reason) list(loss = Inf, logdet = NA_real_, trace = NA_real_,
                                  ridge = NA_real_, ridge_relative = NA_real_,
                                  min_eigen_relative = NA_real_, valid = FALSE,
                                  reason = reason)
  if (!is.finite(scale) || scale <= 0) return(invalid("nonpositive spectral scale"))
  eig <- eigen(S, symmetric = TRUE)
  lambda <- eig$values
  shift <- max(0, ridge_rel * scale - min(lambda))
  lambda <- lambda + shift
  if (any(!is.finite(lambda)) || any(lambda <= 0)) return(invalid("nonpositive regularized eigenvalue"))
  proj <- as.vector(Conj(t(eig$vectors)) %*% J)
  logdet <- sum(log(lambda))
  trace <- sum(Mod(proj)^2 / lambda) / (2 * pi)
  list(loss = logdet + trace, logdet = logdet, trace = trace,
       ridge = shift, ridge_relative = shift / scale,
       min_eigen_relative = min(eig$values) / scale,
       valid = is.finite(logdet + trace), reason = "")
}

cvll_score_prepared <- function(cache, K_grid, energy_normalize = FALSE,
                                ridge_rel = 1e-8, keep_folds = FALSE) {
  if (!inherits(cache, "cvll_cache")) stop("cache must come from cvll_prepare_blocks().")
  K_grid <- sort(unique(cvll_integer_values(K_grid, "K_grid")))
  if (any(K_grid < cache$min_tapers) || any(K_grid > cache$Kmax)) {
    stop("K_grid is outside the prepared feasible taper range.")
  }
  if (!is.logical(energy_normalize) || length(energy_normalize) != 1L || is.na(energy_normalize)) {
    stop("energy_normalize must be TRUE or FALSE.")
  }
  nK <- length(K_grid)
  sum_raw <- sum_energy <- eta_sum <- ridge_sum <- numeric(nK)
  eta_min <- rep(Inf, nK)
  eta_max <- rep(-Inf, nK)
  ridge_max <- numeric(nK)
  ridge_count <- invalid_count <- integer(nK)
  min_eigen <- rep(Inf, nK)
  qgrid <- cache$grid$positive_q
  expected_folds <- cache$B * length(qgrid)
  fold_rows <- if (keep_folds) vector("list", expected_folds * nK) else NULL
  fold_counter <- 0L
  row_counter <- 0L
  K_index <- match(seq_len(cache$Kmax), K_grid)
  for (b in seq_len(cache$B)) {
    for (q in qgrid) {
      fold_counter <- fold_counter + 1L
      fold <- cvll_fold_transforms(cache, b, q, "fast")
      eta_m <- cvll_pair_energy(cache, b, q, fold$donors)
      eta_cum <- cumsum(eta_m)
      Ssum <- matrix(0 + 0i, cache$p, cache$p)
      for (m in seq_len(cache$Kmax)) {
        z <- fold$transforms[, m]
        Ssum <- Ssum + outer(z, Conj(z))
        j <- K_index[m]
        if (is.na(j)) next
        eta <- eta_cum[m] / m
        parts <- cvll_whittle_parts(Ssum / (2 * pi * m), fold$target, ridge_rel)
        raw_loss <- parts$loss
        # For scalar normalization S/eta, the homogeneous ridge scales by 1/eta.
        # The same eigendecomposition therefore gives both exact loss versions.
        energy_loss <- if (parts$valid && is.finite(eta) && eta > 0) {
          parts$logdet - cache$p * log(eta) + eta * parts$trace
        } else Inf
        if (!parts$valid || !is.finite(energy_loss)) invalid_count[j] <- invalid_count[j] + 1L
        sum_raw[j] <- sum_raw[j] + raw_loss
        sum_energy[j] <- sum_energy[j] + energy_loss
        eta_sum[j] <- eta_sum[j] + eta
        eta_min[j] <- min(eta_min[j], eta)
        eta_max[j] <- max(eta_max[j], eta)
        if (parts$valid) {
          ridge_count[j] <- ridge_count[j] + as.integer(parts$ridge > 0)
          ridge_sum[j] <- ridge_sum[j] + parts$ridge_relative
          ridge_max[j] <- max(ridge_max[j], parts$ridge_relative)
          min_eigen[j] <- min(min_eigen[j], parts$min_eigen_relative)
        }
        if (keep_folds) {
          row_counter <- row_counter + 1L
          fold_rows[[row_counter]] <- data.frame(b = b, q = q, omega = q / cache$L,
                                                K = m, eta = eta,
                                                score_raw = raw_loss,
                                                score_energy_normalized = energy_loss,
                                                ridge_relative = parts$ridge_relative,
                                                valid = parts$valid)
        }
      }
    }
  }
  if (!fold_counter) stop("No interior frequency folds are available.")
  score_raw <- sum_raw / fold_counter
  score_energy <- sum_energy / fold_counter
  out <- data.frame(B = cache$B, K = K_grid, L = cache$L,
                    score = if (energy_normalize) score_energy else score_raw,
                    score_raw = score_raw, score_energy_normalized = score_energy,
                    n_folds = fold_counter, invalid_folds = invalid_count,
                    eta_mean = eta_sum / fold_counter, eta_min = eta_min, eta_max = eta_max,
                    ridge_count = ridge_count, ridge_mean_relative = ridge_sum / fold_counter,
                    ridge_max_relative = ridge_max, min_eigen_relative = min_eigen,
                    used_n = cache$layout$used_n, dropped_n = cache$layout$dropped_n,
                    feasible = TRUE, reason = "", stringsAsFactors = FALSE)
  if (keep_folds) attr(out, "folds") <- do.call(rbind, fold_rows[seq_len(row_counter)])
  attr(out, "energy_normalize") <- energy_normalize
  attr(out, "ridge_rel") <- ridge_rel
  out
}

cvll_select_BK <- function(X, B_grid, K_grid, energy_normalize = FALSE,
                           ridge_rel = 1e-8, min_block_length = 50L,
                           min_tapers = NULL, tail_policy = c("drop", "error"),
                           verbose = FALSE) {
  X <- cvll_as_matrix(X)
  B_grid <- sort(unique(cvll_integer_values(B_grid, "B_grid")))
  K_grid <- sort(unique(cvll_integer_values(K_grid, "K_grid")))
  tail_policy <- match.arg(tail_policy)
  if (is.null(min_tapers)) min_tapers <- ncol(X) + 1L
  min_tapers <- cvll_integer_values(min_tapers, "min_tapers")
  min_block_length <- cvll_integer_values(min_block_length, "min_block_length", 0L)
  if (length(min_tapers) != 1L || length(min_block_length) != 1L) stop("Scalar constraints required.")
  answer <- vector("list", length(B_grid))
  for (ib in seq_along(B_grid)) {
    B <- B_grid[ib]
    L <- floor(nrow(X) / B)
    used_n <- B * L
    dropped_n <- nrow(X) - used_n
    reason <- rep("", length(K_grid))
    reason[K_grid < min_tapers] <- "K below min_tapers (default p+1)"
    reason[K_grid >= L^0.7] <- "K must be < L^0.7"
    if (L <= min_block_length) reason[] <- "L must exceed min_block_length"
    if (B > nrow(X)) reason[] <- "B exceeds series length"
    if (tail_policy == "error" && dropped_n > 0L) reason[] <- "B does not divide series length"
    ok <- reason == ""
    ans <- data.frame(B = B, K = K_grid, L = L,
                      score = NA_real_, score_raw = NA_real_, score_energy_normalized = NA_real_,
                      n_folds = 0L, invalid_folds = 0L,
                      eta_mean = NA_real_, eta_min = NA_real_, eta_max = NA_real_,
                      ridge_count = 0L, ridge_mean_relative = NA_real_, ridge_max_relative = NA_real_,
                      min_eigen_relative = NA_real_, used_n = used_n, dropped_n = dropped_n,
                      feasible = ok, reason = reason, stringsAsFactors = FALSE)
    if (any(ok)) {
      if (verbose) message("CVLL B=", B, ", L=", L, ", ", sum(ok), " taper choices")
      cache <- cvll_prepare_blocks(X, B, max(K_grid[ok]), min_block_length,
                                   min_tapers, tail_policy)
      ans[ok, ] <- cvll_score_prepared(cache, K_grid[ok], energy_normalize, ridge_rel)
    }
    answer[[ib]] <- ans
  }
  scores <- do.call(rbind, answer)
  rownames(scores) <- NULL
  valid <- which(scores$feasible & is.finite(scores$score) & scores$invalid_folds == 0L)
  best <- if (length(valid)) scores[valid[which.min(scores$score[valid])], , drop = FALSE] else NULL
  if (is.null(best)) warning("No finite feasible CVLL candidate was found.")
  list(scores = scores, best = best, energy_normalize = energy_normalize,
       settings = list(ridge_rel = ridge_rel, min_block_length = min_block_length,
                       min_tapers = min_tapers, tail_policy = tail_policy,
                       score_frequency = "positive interior", donor_rule = "b-1,b,b+1; adjacent signed bins; no wrap"))
}

# Final full-data estimator: the identical unit-energy sine-taper normalization
# used in CV, with no deletion/gain correction. No inverse is required, so this
# function allows K >= 1. omega=NULL uses the chosen FFT grid; supplying omega
# evaluates the same estimator by direct DFT on a common arbitrary grid.
cvll_fit_multitaper <- function(X, B, K, omega = NULL,
                               frequency = c("positive", "all"),
                               tail_policy = c("drop", "error")) {
  frequency <- match.arg(frequency)
  cache <- cvll_prepare_blocks(X, B, K, min_block_length = 0L,
                               min_tapers = 1L, tail_policy = match.arg(tail_policy))
  if (is.null(omega)) {
    q <- if (frequency == "positive") cache$grid$positive_q else cache$grid$centered_order
    omega <- cache$grid$omega[q + 1L]
    direct <- FALSE
  } else {
    if (!is.numeric(omega) || is.complex(omega) || !length(omega) ||
        any(!is.finite(omega)) || any(omega < -0.5 | omega > 0.5)) {
      stop("omega must be a nonempty real frequency grid in [-0.5, 0.5].")
    }
    q <- NULL
    direct <- TRUE
    E <- exp(-2i * pi * outer(omega, seq.int(0L, cache$L - 1L)))
  }
  nfreq <- length(omega)
  spectrum <- array(0 + 0i, c(cache$p, cache$p, cache$B, nfreq))
  for (b in seq_len(cache$B)) {
    if (direct) {
      Tfit <- array(0 + 0i, c(nfreq, cache$p, K))
      for (m in seq_len(K)) Tfit[, , m] <- E %*% (cache$blocks[[b]]$data * cache$H[, m])
    } else {
      Tfit <- array(cache$blocks[[b]]$tapered[q + 1L, , , drop = FALSE],
                    c(nfreq, cache$p, K))
    }
    for (j in seq_len(nfreq)) {
      Z <- matrix(Tfit[j, , ], cache$p, K)
      spectrum[, , b, j] <- Z %*% Conj(t(Z)) / (2 * pi * K)
    }
  }
  list(spectrum = spectrum, omega = omega, q = q,
       u_b = cache$layout$u_b, B = cache$B, K = K, L = cache$L,
       p = cache$p, Tlen = cache$layout$Tlen, used_n = cache$layout$used_n,
       dropped_n = cache$layout$dropped_n, layout = cache$layout,
       convention = "angular-frequency spectral density evaluated at omega cycles/sample")
}

cvll_check_fast_update <- function(cache, b, q, K = cache$Kmax, tolerance = 1e-10) {
  fast <- cvll_fold_prediction(cache, b, q, K, TRUE, "fast")
  literal <- cvll_fold_prediction(cache, b, q, K, TRUE, "literal")
  transform_error <- max(Mod(fast$transforms - literal$transforms))
  spectrum_error <- max(Mod(fast$spectrum - literal$spectrum))
  scale <- max(1, max(Mod(literal$transforms)))
  list(pass = transform_error <= tolerance * scale,
       transform_error = transform_error, spectrum_error = spectrum_error,
       relative_transform_error = transform_error / scale,
       inverse_imaginary_error = literal$inverse_imaginary_error,
       eta = fast$eta, b = b, q = q, K = K)
}
