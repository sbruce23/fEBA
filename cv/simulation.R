# Reproduce the additional CV simulation validation using base R only.
# Run from any directory: Rscript /path/to/fEBA/cv/simulation.R [n_rep] [output_dir] [cores]
# Defaults: 50 paired seeds, cv/generated, one worker. Sourcing does not run a study.
# See README.md for the method, references, and interpretation of this validation.

.cvll_simulation_file <- local({
  paths <- lapply(sys.frames(), function(frame) frame$ofile)
  paths <- Filter(function(x) is.character(x) && length(x) == 1L, paths)
  if (length(paths)) {
    path <- paths[[length(paths)]]
  } else {
    args <- grep("^--file=", commandArgs(trailingOnly = FALSE), value = TRUE)
    if (length(args) != 1L) stop("Cannot locate simulation.R; use source() or Rscript.")
    path <- sub("^--file=", "", args)
  }
  normalizePath(path, mustWork = TRUE)
})
.cvll_simulation_dir <- dirname(.cvll_simulation_file)
source(file.path(.cvll_simulation_dir, "fEBA_cv.R"), local = TRUE)

# The following numerical DGP and risk-evaluation routines are unchanged from
# the completed 50-seed study. The driver below writes only compact summaries.
cvll_truth_by_blocks <- function(truth, B) {
    L <- floor(truth$Tlen/B)
    times <- pmax(1L, pmin(truth$Tlen, round(truth$u * truth$Tlen)))
    if (any(times > B * L))
        stop("Common truth grid extends beyond retained data.")
    block <- (times - 1L)%/%L + 1L
    p <- truth$p
    nf <- length(truth$omega)
    Fbar <- array(0 + (0+0i), c(p, p, B, nf))
    weights <- numeric(B)
    for (b in seq_len(B)) {
        ii <- which(block == b)
        if (!length(ii))
            stop("Truth grid must cover every candidate block.")
        weights[b] <- length(ii)/length(times)
        for (j in seq_len(nf)) {
            Fbar[, , b, j] <- apply(truth$F[, , ii, j, drop = FALSE], c(1, 2), mean)
        }
    }
    list(Fbar = Fbar, weights = weights, logdet_mean = mean(truth$logdet), frob_mean = mean(truth$frob),
        block = block, p = p, B = B, L = L, omega = truth$omega)
}

cvll_truth_risk <- function(fit, block_truth, ridge_rel = 1e-08) {
    kl <- frob_terms <- 0
    ridge_count <- 0L
    for (b in seq_len(fit$B)) for (j in seq_along(fit$omega)) {
        G <- fit$spectrum[, , b, j]
        G <- (G + Conj(t(G)))/2
        eig <- eigen(G, symmetric = TRUE)
        shift <- max(0, ridge_rel * mean(Re(diag(G))) - min(eig$values))
        vals <- eig$values + shift
        if (any(vals <= 0))
            return(c(kl_risk = Inf, relative_frobenius = Inf, risk_ridge_count = NA))
        if (shift > 0) {
            G <- G + diag(fit$p) * shift
            ridge_count <- ridge_count + 1L
        }
        F <- block_truth$Fbar[, , b, j]
        rotated_F <- Conj(t(eig$vectors)) %*% F %*% eig$vectors
        tr <- sum(Re(diag(rotated_F))/vals)
        weight <- block_truth$weights[b]/length(fit$omega)
        kl <- kl + weight * (sum(log(vals)) + tr)
        frob_terms <- frob_terms + weight * (sum(Mod(G)^2) - 2 * Re(sum(Conj(G) * F)))
    }
    c(kl_risk = kl - block_truth$logdet_mean - fit$p, relative_frobenius = (frob_terms + block_truth$frob_mean)/block_truth$frob_mean,
        risk_ridge_count = ridge_count)
}

interior_design <- function(Tlen = 2400L, amplitude = 0.55, cycles = 2, radii = c(0.88, 0.9, 0.86)) {
    centers <- c(0.08, 0.2, 0.34)
    phi1 <- 2 * radii * cos(2 * pi * centers)
    phi2 <- -radii^2
    innovation_var <- (1 + phi2) * ((1 - phi2)^2 - phi1^2)/(1 - phi2)
    M <- rbind(rep(1/sqrt(3), 3), c(1, 0, -1)/sqrt(2), c(1, -2, 1)/sqrt(6))
    list(Tlen = Tlen, p = 3L, centers = centers, radii = radii, phi1 = phi1, phi2 = phi2, innovation_var = innovation_var,
        M = M, delays = c(0L, 1L, 2L), amplitude = amplitude, cycles = cycles, phases = 2 * pi * c(0,
            1, 2)/3, burnin = 1000L)
}

interior_amplitudes <- function(spec, u) {
    exp(spec$amplitude * sin(outer(2 * pi * spec$cycles * u, spec$phases, "+")))
}

interior_truth <- function(spec, u = (seq_len(192L) - 0.5)/192, omega = (seq_len(96L) - 0.5)/(2 * 96)) {
    p <- spec$p
    A <- interior_amplitudes(spec, u)
    F <- array(0 + (0+0i), c(p, p, length(u), length(omega)))
    logdet <- frob <- matrix(0, length(u), length(omega))
    for (j in seq_along(omega)) {
        w <- omega[j]
        latent_f <- spec$innovation_var/(2 * pi * Mod(1 - spec$phi1 * exp(-(0+2i) * pi * w) - spec$phi2 *
            exp(-(0+4i) * pi * w))^2)
        Q <- diag(exp(-(0+2i) * pi * w * spec$delays)) %*% spec$M
        stationary_f <- Q %*% diag(latent_f) %*% Conj(t(Q))
        for (i in seq_along(u)) {
            f <- stationary_f * outer(A[i, ], A[i, ])
            F[, , i, j] <- f
            logdet[i, j] <- sum(log(eigen(f, symmetric = TRUE, only.values = TRUE)$values))
            frob[i, j] <- sum(Mod(f)^2)
        }
    }
    list(F = F, logdet = logdet, frob = frob, u = u, omega = omega, Tlen = spec$Tlen, p = p, scenario = "modulated_stationary_AR2")
}

growth_stationary_Y <- function(spec, seed) {
  RNGkind("Mersenne-Twister", "Inversion", "Rejection")
  set.seed(seed)
  n <- spec$burnin + max(spec$delays) + spec$Tlen
  eps <- matrix(rnorm(n * spec$p), n, spec$p)
  Z <- matrix(0, n, spec$p)
  for (t in seq.int(3L, n)) {
    Z[t, ] <- spec$phi1 * Z[t - 1L, ] + spec$phi2 * Z[t - 2L, ] + sqrt(spec$innovation_var) * eps[t, ]
  }
  tt <- spec$burnin + max(spec$delays) + seq_len(spec$Tlen)
  Y <- matrix(0, spec$Tlen, spec$p)
  for (j in seq_len(spec$p)) Y[, j] <- as.vector(Z[tt - spec$delays[j], , drop = FALSE] %*% spec$M[j, ])
  Y
}

growth_dataset <- function(Ymax, spec, Tlen) {
  if (Tlen > nrow(Ymax)) stop("Tlen exceeds the shared stationary realization.")
  Ymax[seq_len(Tlen), , drop = FALSE] * interior_amplitudes(spec, seq_len(Tlen) / Tlen)
}

growth_midpoint_dft <- function(weighted_data, nf) {
  nfft <- 4L * nf
  L <- nrow(weighted_data)
  if (L > nfft) {
    padded <- rowsum(weighted_data, (seq_len(L) - 1L) %% nfft, reorder = FALSE)
  } else if (L < nfft) {
    padded <- rbind(weighted_data, matrix(0, nfft - L, ncol(weighted_data)))
  } else padded <- weighted_data
  mvfft(padded)[2L * seq_len(nf), , drop = FALSE]
}

growth_candidate_risks <- function(X, scores, truth, ridge_rel = 1e-8) {
  scores$kl_risk <- scores$relative_frobenius <- NA_real_
  scores$risk_ridge_count <- NA_integer_
  nf <- length(truth$omega)
  expected_omega <- (seq_len(nf) - .5) / (2 * nf)
  midpoint <- max(abs(truth$omega - expected_omega)) < 1e-13
  for (B in unique(scores$B[scores$feasible])) {
    rows <- which(scores$B == B & scores$feasible)
    KK <- scores$K[rows]
    Kmax <- max(KK)
    cch <- cvll_prepare_blocks(X, B, Kmax, min_tapers = 5L, tail_policy = "error")
    bt <- cvll_truth_by_blocks(truth, B)
    if (!midpoint) E <- exp(-2i * pi * outer(truth$omega, seq.int(0L, cch$L - 1L)))
    TT <- array(0 + 0i, c(nf, cch$p, B, Kmax))
    for (b in seq_len(B)) for (m in seq_len(Kmax)) {
      weighted <- cch$blocks[[b]]$data * cch$H[, m]
      TT[, , b, m] <- if (midpoint) growth_midpoint_dft(weighted, nf) else E %*% weighted
    }
    Ssum <- array(0 + 0i, c(cch$p, cch$p, B, nf))
    for (m in seq_len(Kmax)) {
      for (r in seq_len(cch$p)) for (s in seq.int(r, cch$p)) {
        tr <- matrix(TT[, r, , m], nf, B)
        ts <- matrix(TT[, s, , m], nf, B)
        Ssum[r, s, , ] <- Ssum[r, s, , ] + t(tr * Conj(ts))
        if (s != r) Ssum[s, r, , ] <- Conj(Ssum[r, s, , ])
      }
      at <- match(m, KK)
      if (is.na(at)) next
      fit <- list(spectrum = Ssum / (2 * pi * m), B = B, K = m,
                  L = cch$L, p = cch$p, omega = truth$omega)
      rr <- cvll_truth_risk(fit, bt, ridge_rel = ridge_rel)
      scores[rows[at], c("kl_risk", "relative_frobenius", "risk_ridge_count")] <- as.list(rr)
    }
  }
  scores
}

# Fifty replicates reproduce the distributed results; smaller values provide
# shorter checks with the first prespecified seeds, not a different design.
cvll_simulation_config <- function(n_rep = 50L) {
  n_rep <- cvll_integer_values(n_rep, "n_rep")
  if (length(n_rep) != 1L) stop("n_rep must be one positive integer.")
  list(T_values = c(1200L, 2400L, 4800L, 9600L),
       B_grid = c(1L, 2L, 4L, 6L, 8L, 12L, 16L, 24L, 32L, 48L, 64L, 96L),
       K_grid = c(5L, 8L, 12L, 16L, 24L, 32L, 48L, 64L, 96L),
       seeds = 51000L + seq_len(n_rep), n_u = 384L, n_omega = 192L,
       min_tapers = 5L, min_block_length = 50L, ridge_rel = 1e-8,
       spec = interior_design(Tlen = 9600L))
}

# Return one paired replicate in memory. The practical CV choice is recorded
# before the known spectrum is used to calculate any candidate's loss.
cvll_simulate_seed <- function(seed, config = cvll_simulation_config()) {
  Ymax <- growth_stationary_Y(config$spec, seed)
  truth <- interior_truth(config$spec,
                          u = (seq_len(config$n_u) - .5) / config$n_u,
                          omega = (seq_len(config$n_omega) - .5) / (2 * config$n_omega))
  per_replication <- candidates <- vector("list", length(config$T_values))
  for (j in seq_along(config$T_values)) {
    Tlen <- config$T_values[j]
    X <- growth_dataset(Ymax, config$spec, Tlen)
    cv <- cvll_select_BK(X, config$B_grid, config$K_grid,
                         energy_normalize = FALSE, ridge_rel = config$ridge_rel,
                         min_tapers = config$min_tapers,
                         min_block_length = config$min_block_length,
                         tail_policy = "error")
    if (is.null(cv$best)) stop("No finite CV choice for seed=", seed, ", T=", Tlen)
    chosen_cv <- cv$best[, c("B", "K"), drop = FALSE]
    truth$Tlen <- Tlen
    scores <- growth_candidate_risks(X, cv$scores, truth, config$ridge_rel)
    valid <- which(scores$feasible)
    if (any(!is.finite(scores$kl_risk[valid]))) {
      stop("Nonfinite feasible truth risk for seed=", seed, ", T=", Tlen)
    }
    icv <- which(scores$B == chosen_cv$B & scores$K == chosen_cv$K)
    ior <- valid[which.min(scores$kl_risk[valid])]
    oracle <- scores$kl_risk[ior]
    if (oracle <= 0) stop("Nonpositive oracle loss; inspect numerical evaluation.")
    per_replication[[j]] <- data.frame(
      Tlen = Tlen, seed = seed, cv_B = scores$B[icv], cv_K = scores$K[icv],
      oracle_B = scores$B[ior], oracle_K = scores$K[ior],
      cv_risk = scores$kl_risk[icv], oracle_risk = oracle,
      regret = scores$kl_risk[icv] - oracle,
      ratio = scores$kl_risk[icv] / oracle)
    scores$Tlen <- Tlen
    scores$seed <- seed
    candidates[[j]] <- scores
    message(sprintf("seed=%d T=%d CV=(%d,%d) oracle=(%d,%d) loss ratio=%.4f",
                    seed, Tlen, scores$B[icv], scores$K[icv],
                    scores$B[ior], scores$K[ior], scores$kl_risk[icv] / oracle))
  }
  list(per_replication = do.call(rbind, per_replication),
       candidates = do.call(rbind, candidates))
}

# Descriptive summaries use each replication's own oracle for the loss ratios.
# The best fixed pair instead minimizes candidate loss averaged over replicates.
cvll_simulation_summary <- function(per_replication, mean_candidate_risks) {
  rows <- lapply(sort(unique(per_replication$Tlen)), function(Tlen) {
    z <- per_replication[per_replication$Tlen == Tlen, , drop = FALSE]
    surface <- mean_candidate_risks[mean_candidate_risks$Tlen == Tlen, , drop = FALSE]
    surface <- surface[order(surface$mean_risk, surface$B, surface$K), , drop = FALSE]
    counts <- aggregate(rep(1L, nrow(z)),
                        by = list(B = z$cv_B, K = z$cv_K), FUN = sum)
    counts <- counts[order(-counts$x, counts$B, counts$K), , drop = FALSE]
    data.frame(Tlen = Tlen, n_rep = nrow(z),
               best_fixed_B = surface$B[1L], best_fixed_K = surface$K[1L],
               mean_cv_risk = mean(z$cv_risk), mean_oracle_risk = mean(z$oracle_risk),
               mean_ratio = mean(z$ratio),
               exact_count = sum(z$cv_B == z$oracle_B & z$cv_K == z$oracle_K),
               within_1pct_count = sum(z$ratio <= 1.01),
               within_5pct_count = sum(z$ratio <= 1.05),
               within_10pct_count = sum(z$ratio <= 1.10),
               median_excess_pct = 100 * median(z$ratio - 1),
               cv_modal_B = counts$B[1L], cv_modal_K = counts$K[1L],
               cv_modal_count = counts$x[1L])
  })
  do.call(rbind, rows)
}

cvll_simulation_design_text <- function(config, diagnostics = NULL) {
  c("ADDITIONAL CV VALIDATION: PAIRED SERIES-LENGTH STUDY",
    "This is additional validation, separate from the accepted paper's simulation tables.",
    sprintf("Replicates per length: %d; seeds: %d through %d.", length(config$seeds),
            min(config$seeds), max(config$seeds)),
    paste("Lengths T:", paste(config$T_values, collapse = ", ")),
    paste("Candidate B:", paste(config$B_grid, collapse = ", ")),
    paste("Candidate K:", paste(config$K_grid, collapse = ", ")),
    "Feasible pairs: B divides T, L=T/B > 50, 5 <= K < L^0.7.",
    "All observations are used. These practical constraints do not assert asymptotic optimality.",
    "", "DATA GENERATION",
    "Three independent Gaussian AR(2) series with pole frequencies (0.08, 0.20, 0.34)",
    "cycles/sample and radii (0.88, 0.90, 0.86). For component j:",
    "phi1_j = 2*r_j*cos(2*pi*f_j), phi2_j = -r_j^2; innovation variance",
    "(1+phi2_j)*((1-phi2_j)^2-phi1_j^2)/(1-phi2_j) gives unit stationary variance.",
    "Generate from zero with 1000 burn-in observations and two extra delay observations.",
    "Mixing matrix rows: (1,1,1)/sqrt(3), (1,0,-1)/sqrt(2), (1,-2,1)/sqrt(6).",
    "Apply delays (0,1,2) to the mixed observed channels, then amplitudes",
    "a_j(u)=exp(0.55*sin(4*pi*u + 2*pi*(j-1)/3)), u=t/T.",
    "Each seed generates the stationary mixed/delayed series once at T=9600.",
    "Shorter lengths share prefixes of that realization; modulation is applied at t/T.",
    "The two cycles in normalized time remain fixed as T increases.",
    "Coherence and phase are constant in time in this design; spectral powers vary.",
    "RNG: Mersenne-Twister, Inversion, Rejection; explicit seed for each replicate.",
    "", "CV AND KNOWN-TRUTH ASSESSMENT",
    "CV uses the raw negative log-likelihood criterion, energy_normalize=FALSE.",
    "Mean-zero inputs, no additional detrending or block standardization.",
    "Interior positive Fourier frequencies are scored; the donor block neighborhood",
    "includes b-1, b, b+1, clipped to the available blocks.",
    "Each CV choice is computed using only the simulated observations before truth scoring.",
    sprintf("Truth quadrature: %d time midpoints x %d positive-frequency midpoints.",
            config$n_u, config$n_omega),
    "u_i=(i-0.5)/384 and omega_j=(j-0.5)/(2*192), in cycles/sample.",
    "F(u,omega)=A(u) D(omega) M diag(f_j(omega)) M* D(omega)* A(u),",
    "where D_jj=exp(-2*pi*i*omega*delay_j); each AR density includes 1/(2*pi).",
    "Loss averages logdet(G)+tr(G^{-1}F)-logdet(F)-p with p=3, G=fitted spectrum.",
    "Every fitted candidate is evaluated on that same grid, using exact midpoint DFTs.",
    "A blockwise fitted spectrum is constant in time within its block; the truth is not.",
    "The replication oracle minimizes loss among fitted candidates for that dataset.",
    "The empirical best fixed pair minimizes candidate loss averaged over all replicates.",
    "The mean ratio averages individual CV/oracle loss ratios, not a ratio of mean losses.",
    "Near-optimal counts use relative excess thresholds 1%, 5%, and 10%.",
    "Numerical ties in summaries are resolved by smaller B, then smaller K.",
    "The spectral-matrix loss assesses tuning, not downstream fEBA band recovery.",
    if (!is.null(diagnostics)) c("", "NUMERICAL DIAGNOSTICS", diagnostics),
    "", "OUTPUTS",
    "per_replication.csv: one row per paired seed and length, with CV/oracle pairs and losses.",
    "mean_candidate_risks.csv: mean CV score, mean truth loss and its Monte Carlo SE",
    "for each feasible (T,B,K); no rows for infeasible candidates.",
    "summary.csv: four descriptive rows, one per series length.",
    "No trajectories, checkpoints, or per-candidate replicate files are written.")
}

# Run from scratch. Defaults write to cv/generated, preserving the supplied
# results. Existing result files require an explicit overwrite=TRUE in R.
run_cvll_simulation <- function(n_rep = 50L,
                                output_dir = file.path(.cvll_simulation_dir, "generated"),
                                cores = 1L, overwrite = FALSE) {
  config <- cvll_simulation_config(n_rep)
  cores <- cvll_integer_values(cores, "cores")
  if (length(cores) != 1L) stop("cores must be one positive integer.")
  if (!is.logical(overwrite) || length(overwrite) != 1L || is.na(overwrite)) {
    stop("overwrite must be TRUE or FALSE.")
  }
  outputs <- c("per_replication.csv", "mean_candidate_risks.csv", "summary.csv", "design.txt")
  if (!overwrite && any(file.exists(file.path(output_dir, outputs)))) {
    stop("Result files already exist in output_dir; choose a fresh directory or set overwrite=TRUE.")
  }
  cores <- min(cores, length(config$seeds))
  if (cores == 1L) {
    runs <- lapply(config$seeds, cvll_simulate_seed, config = config)
  } else {
    # Standard PSOCK workers support Windows, macOS, and Linux. Source the same
    # file in each worker, with its CLI guard disabled naturally by source().
    cluster <- parallel::makePSOCKcluster(cores, outfile = "")
    on.exit(parallel::stopCluster(cluster), add = TRUE)
    parallel::clusterCall(cluster, function(path) {
      source(path, local = .GlobalEnv)
      NULL
    }, .cvll_simulation_file)
    runs <- parallel::parLapply(cluster, config$seeds, function(seed, config) {
      cvll_simulate_seed(seed, config)
    }, config = config)
  }
  per_replication <- do.call(rbind, lapply(runs, `[[`, "per_replication"))
  per_replication <- per_replication[order(per_replication$Tlen, per_replication$seed), ]
  all <- do.call(rbind, lapply(runs, `[[`, "candidates"))
  feasible <- all[all$feasible, , drop = FALSE]
  mean_candidate_risks <- aggregate(cbind(score_raw, kl_risk) ~ Tlen + B + K + L,
                                    data = feasible, FUN = mean)
  names(mean_candidate_risks)[5:6] <- c("mean_cv_score", "mean_risk")
  mcse <- aggregate(kl_risk ~ Tlen + B + K, data = feasible,
                    FUN = function(x) sd(x) / sqrt(length(x)))
  names(mcse)[4L] <- "mcse_risk"
  mean_candidate_risks <- merge(mean_candidate_risks, mcse, by = c("Tlen", "B", "K"))
  mean_candidate_risks <- mean_candidate_risks[
    order(mean_candidate_risks$Tlen, mean_candidate_risks$B, mean_candidate_risks$K),
    c("Tlen", "B", "K", "L", "mean_cv_score", "mean_risk", "mcse_risk")]
  summary <- cvll_simulation_summary(per_replication, mean_candidate_risks)
  diagnostics <- c(sprintf("Feasible candidate assessments: %d; all truth losses finite.", nrow(feasible)),
                   sprintf("CV ridge activations: %d.", sum(feasible$ridge_count)),
                   sprintf("Truth-loss ridge activations: %d.", sum(feasible$risk_ridge_count)),
                   sprintf("Invalid CV folds: %d.", sum(feasible$invalid_folds)))
  dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)
  write.csv(per_replication, file.path(output_dir, outputs[1L]), row.names = FALSE)
  write.csv(mean_candidate_risks, file.path(output_dir, outputs[2L]), row.names = FALSE)
  write.csv(summary, file.path(output_dir, outputs[3L]), row.names = FALSE)
  writeLines(cvll_simulation_design_text(config, diagnostics), file.path(output_dir, outputs[4L]))
  print(summary, row.names = FALSE)
  invisible(list(config = config, per_replication = per_replication,
                 mean_candidate_risks = mean_candidate_risks, summary = summary,
                 candidate_scores = all))
}

if (sys.nframe() == 0L) {
  args <- commandArgs(trailingOnly = TRUE)
  if (length(args) > 3L) stop("Usage: Rscript simulation.R [n_rep] [output_dir] [cores]")
  n_rep <- if (length(args) >= 1L) as.numeric(args[1L]) else 50L
  output_dir <- if (length(args) >= 2L) args[2L] else file.path(.cvll_simulation_dir, "generated")
  cores <- if (length(args) >= 3L) as.numeric(args[3L]) else 1L
  run_cvll_simulation(n_rep, output_dir, cores)
}
