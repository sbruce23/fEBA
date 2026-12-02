# Small standalone CV example; base R only.
# From the repository root: Rscript cv/example.R
# Or: source("cv/example.R"); example <- run_cv_example()
# Uses the first prespecified validation seed at T=1200; no oracle is evaluated.

.cv_example_dir <- local({
  source_files <- unlist(lapply(sys.frames(), function(frame) frame$ofile))
  script_arg <- grep("^--file=", commandArgs(FALSE), value = TRUE)
  script_file <- if (length(source_files)) tail(source_files, 1L) else
    if (length(script_arg)) sub("^--file=", "", script_arg[1L]) else
      stop("Run this file with Rscript or source().")
  dirname(normalizePath(script_file, mustWork = TRUE))
})
source(file.path(.cv_example_dir, "simulation.R"), local = TRUE)

run_cv_example <- function(seed = 51001L) {
  config <- cvll_simulation_config(n_rep = 1L)
  Tlen <- 1200L
  # Preserve the paired study's stationary realization of length 9600 before
  # extracting and modulating its first 1200 observations. Sourcing the study
  # file above only loads functions; it does not run a simulation assessment.
  Y <- growth_stationary_Y(config$spec, seed)
  X <- growth_dataset(Y, config$spec, Tlen)

  # The same three components are used for every candidate. All B divide Tlen.
  cv <- cvll_select_BK(
    X, B_grid = config$B_grid, K_grid = config$K_grid,
    min_tapers = config$min_tapers,
    energy_normalize = FALSE, tail_policy = "error"
  )
  if (is.null(cv$best)) stop("No feasible CV candidate was selected.")
  choice <- data.frame(B = cv$best$B, N = cv$best$L, K = cv$best$K,
                       bandwidth = (cv$best$K + 1) / (cv$best$L + 1),
                       CV_score = cv$best$score)
  cat("Selected block/taper settings for the standalone CV example:\n")
  print(choice, row.names = FALSE)
  valid <- cv$scores[cv$scores$feasible & is.finite(cv$scores$score), ]
  cat("\nEight lowest feasible CV scores:\n")
  print(head(valid[order(valid$score), c("B", "K", "L", "score")], 8L),
        row.names = FALSE)
  cat("\nAll ", nrow(cv$scores), " candidates, including ",
      sum(!cv$scores$feasible), " infeasible combinations, are in cv$scores.\n",
      sep = "")

  fit <- cvll_fit_multitaper(X, B = choice$B, K = choice$K,
                            tail_policy = "error")
  cat("\nSpectrum dimensions (component, component, block, frequency): ",
      paste(dim(fit$spectrum), collapse = " x "), "\n", sep = "")
  invisible(list(data = X, cv = cv, choice = choice, fit = fit))
}

if (sys.nframe() == 0L) run_cv_example()
