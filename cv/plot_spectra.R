# True and CV-selected spectra for the first prespecified paired replication.
# Base R only. From the repository root:
#   Rscript cv/plot_spectra.R cv/results cv/figures
# Add TRUE as the third argument to rerun and verify the two CV selections.
# Sourcing defines plot_cv_spectra() without fitting or opening a graphics device.

.cv_spectra_dir <- local({
  source_files <- unlist(lapply(sys.frames(), function(frame) frame$ofile))
  script_arg <- grep("^--file=", commandArgs(FALSE), value = TRUE)
  script_file <- if (length(source_files)) tail(source_files, 1L) else
    if (length(script_arg)) sub("^--file=", "", script_arg[1L]) else
      stop("Run this file with Rscript or source().")
  dirname(normalizePath(script_file, mustWork = TRUE))
})
source(file.path(.cv_spectra_dir, "simulation.R"), local = TRUE)

cv_spectra_check <- function(F) {
  if (length(dim(F)) != 4L || !identical(dim(F)[1:2], c(3L, 3L)) ||
      any(!is.finite(F))) stop("Expected a finite three-component spectral array.")
  scale <- max(Mod(F))
  if (max(Mod(F - Conj(aperm(F, c(2, 1, 3, 4))))) > 1e-10 * scale) {
    stop("The spectral matrix is not Hermitian.")
  }
  for (j in 1:3) if (any(Re(F[j, j, , ]) <= 0)) stop("Nonpositive spectral power.")
  for (pair in list(c(1L, 2L), c(1L, 3L), c(2L, 3L))) {
    coh <- Mod(F[pair[1L], pair[2L], , ])^2 /
      (Re(F[pair[1L], pair[1L], , ]) * Re(F[pair[2L], pair[2L], , ]))
    if (any(coh < 0 | coh > 1 + 1e-10)) stop("Squared coherence is outside [0, 1].")
  }
  invisible(TRUE)
}

cv_spectra_data <- function(results_dir, verify_cv = FALSE) {
  if (!is.logical(verify_cv) || length(verify_cv) != 1L || is.na(verify_cv)) {
    stop("verify_cv must be TRUE or FALSE.")
  }
  path <- file.path(results_dir, "per_replication.csv")
  runs <- read.csv(path, stringsAsFactors = FALSE)
  required <- c("Tlen", "seed", "cv_B", "cv_K")
  if (!all(required %in% names(runs))) stop("Unexpected columns in ", path)
  seed <- 51001L
  lengths <- c(2400L, 9600L)
  selected <- runs[runs$seed == seed & runs$Tlen %in% lengths, required]
  if (nrow(selected) != 2L || anyDuplicated(selected$Tlen) ||
      !setequal(selected$Tlen, lengths)) stop("Missing or duplicate example selections.")
  selected <- selected[match(lengths, selected$Tlen), , drop = FALSE]
  config <- cvll_simulation_config()
  if (any(!selected$cv_B %in% config$B_grid) ||
      any(!selected$cv_K %in% config$K_grid)) stop("Example selection is outside the candidate grid.")
  u <- (seq_len(384L) - 0.5) / 384
  omega <- (seq_len(256L) - 0.5) / (2 * 256)
  truth <- interior_truth(config$spec, u = u, omega = omega)
  cv_spectra_check(truth$F)
  # One stationary realization at the largest study length preserves the
  # paired design and R's column-wise random-number generation exactly.
  Y <- growth_stationary_Y(config$spec, seed)
  cases <- list(truth$F)
  metadata <- vector("list", length(lengths))
  for (i in seq_along(lengths)) {
    Tlen <- lengths[i]
    X <- growth_dataset(Y, config$spec, Tlen)
    B <- selected$cv_B[i]
    K <- selected$cv_K[i]
    if (verify_cv) {
      cv <- cvll_select_BK(X, config$B_grid, config$K_grid,
                          energy_normalize = FALSE, ridge_rel = config$ridge_rel,
                          min_tapers = config$min_tapers,
                          min_block_length = config$min_block_length,
                          tail_policy = "error")
      if (is.null(cv$best) || cv$best$B != B || cv$best$K != K) {
        stop("Recomputed CV selection differs from the saved result at T = ", Tlen)
      }
      message(sprintf("Verified seed=%d T=%d: CV selects B=%d, K=%d", seed, Tlen, B, K))
    }
    fit <- cvll_fit_multitaper(X, B, K, omega = omega, tail_policy = "error")
    if (fit$dropped_n != 0L || fit$used_n != Tlen) stop("The example dropped observations.")
    # This is a piecewise-constant time estimate, evaluated directly at every
    # display frequency. No interpolation or additional smoothing is applied.
    block <- as.integer(floor(u * B)) + 1L
    if (any(block < 1L | block > B) || length(unique(block)) != B) {
      stop("The display grid does not cover every fitted block.")
    }
    G <- fit$spectrum[, , block, , drop = FALSE]
    cv_spectra_check(G)
    cases[[i + 1L]] <- G
    metadata[[i]] <- data.frame(Tlen = Tlen, seed = seed, B = B, K = K,
                               N = fit$L, bandwidth = (K + 1) / (fit$L + 1),
                               n_time = length(u), n_frequency = length(omega),
                               selection = "CV", display = "direct DFT; constant within blocks")
  }
  # Positive channel amplitudes cancel from this design's true coherence.
  for (pair in list(c(1L, 2L), c(1L, 3L), c(2L, 3L))) {
    C <- Mod(truth$F[pair[1L], pair[2L], , ])^2 /
      (Re(truth$F[pair[1L], pair[1L], , ]) * Re(truth$F[pair[2L], pair[2L], , ]))
    if (max(apply(C, 2, function(z) diff(range(z)))) > 1e-10) {
      stop("Unexpected time variation in true coherence.")
    }
  }
  list(cases = cases, u = u, omega = omega,
       metadata = do.call(rbind, metadata), seed = seed)
}

cv_spectra_values <- function(F, pair, kind) {
  j <- pair[1L]
  k <- pair[2L]
  switch(kind,
         power = Re(F[j, j, , ]),
         real = Re(F[j, k, , ]),
         imaginary = Im(F[j, k, , ]),
         coherence = Mod(F[j, k, , ])^2 / (Re(F[j, j, , ]) * Re(F[k, k, , ])))
}

cv_spectra_draw <- function(data, kind) {
  titles <- c(power = "Time-varying power spectra",
              real = "Real parts of the time-varying cross-spectra",
              imaginary = "Imaginary parts of the time-varying cross-spectra",
              coherence = "Magnitude-squared coherence")
  pairs <- if (kind == "power") list(c(1L, 1L), c(2L, 2L), c(3L, 3L)) else
    list(c(1L, 2L), c(1L, 3L), c(2L, 3L))
  # Magma color anchors keep the plotting script independent of extra packages.
  magma <- colorRampPalette(c("#000004", "#0a0822", "#1d1147", "#36106b", "#51127c",
                             "#6a1c81", "#832681", "#9c2e7f", "#b73779", "#d0416f",
                             "#e75263", "#f56b5c", "#fc8961", "#fea772", "#fec488",
                             "#fde2a3", "#fcfdbf"))(256)
  palette <- if (kind == "power") magma else if (kind == "coherence")
    hcl.colors(256, "Viridis") else rev(hcl.colors(257, "RdBu"))
  par(fig = c(0, 1, 0, 1), mar = rep(0, 4), family = "sans", ps = 11,
      fg = "#182D3D", col.axis = "#182D3D", col.lab = "#182D3D",
      xaxs = "i", yaxs = "i", cex = 1, xpd = NA, mgp = c(3, 0.65, 0),
      las = 0, bg = "white")
  plot.new()
  plot.window(c(0, 1), c(0, 1))
  left <- 0.080
  width <- 0.2566667
  gap <- 0.025
  centers <- left + (0:2) * (width + gap) + width / 2
  foot <- if (kind == "power") "Power uses a log color scale; each row shares its scale across columns." else
    if (kind == "coherence") "True coherence is constant in time because channel-amplitude factors cancel." else
      "Each row shares a symmetric color scale centered at zero across columns."
  top <- c(0.845, 0.590, 0.335)
  height <- 0.215
  time_edges <- seq(0, 1, length.out = length(data$u) + 1L)
  frequency_edges <- seq(0, 0.5, length.out = length(data$omega) + 1L)
  for (r in seq_along(pairs)) {
    pair <- pairs[[r]]
    values <- lapply(data$cases, cv_spectra_values, pair = pair, kind = kind)
    if (kind == "power") {
      values <- lapply(values, log10)
      zlim <- range(unlist(values))
    } else if (kind == "coherence") {
      zlim <- c(0, 1)
    } else {
      limit <- max(abs(unlist(values)))
      zlim <- c(-limit, limit)
    }
    label <- if (kind == "power") bquote(F[.(pair[1L]) * .(pair[2L])]) else
      if (kind == "coherence") bquote(C[.(pair[1L]) * .(pair[2L])]) else
        if (kind == "real") bquote(Re~F[.(pair[1L]) * .(pair[2L])]) else
          bquote(Im~F[.(pair[1L]) * .(pair[2L])])
    for (column in seq_along(values)) {
      x0 <- left + (column - 1L) * (width + gap)
      par(fig = c(x0, x0 + width, top[r] - height, top[r]), mar = rep(0, 4), new = TRUE)
      image(time_edges, frequency_edges, values[[column]], zlim = zlim,
            col = palette, axes = FALSE, xlab = "", ylab = "", useRaster = TRUE)
      box(col = "#6B7780", lwd = 0.5)
      if (column == 1L) {
        axis(2, at = seq(0, 0.5, 0.1), las = 1, cex.axis = 0.87, tck = -0.018)
        mtext(label, side = 3, line = 0.20, adj = 0, cex = 1.04)
      }
      if (r == 3L) axis(1, at = seq(0, 1, 0.25), cex.axis = 0.87, tck = -0.018)
    }
    par(fig = c(0.928, 0.943, top[r] - height, top[r]), mar = rep(0, 4), new = TRUE)
    breaks <- seq(zlim[1L], zlim[2L], length.out = length(palette) + 1L)
    image(c(0, 1), breaks, matrix(head(breaks, -1L) + diff(breaks) / 2, nrow = 1L),
          zlim = zlim, col = palette, axes = FALSE, xlab = "", ylab = "", useRaster = TRUE)
    box(col = "#6B7780", lwd = 0.5)
    if (kind == "power") {
      ticks <- seq(ceiling(zlim[1L]), floor(zlim[2L]))
      labels <- as.expression(lapply(ticks, function(x) bquote(10^.(x))))
    } else {
      ticks <- if (kind == "coherence") c(0, 0.5, 1) else pretty(zlim, n = 4L)
      ticks <- ticks[ticks >= zlim[1L] & ticks <= zlim[2L]]
      labels <- format(ticks, trim = TRUE, scientific = FALSE)
    }
    axis(4, at = ticks, labels = labels, las = 1, cex.axis = 0.80, tck = -0.25)
  }
  # Draw shared annotations last and outside panel clipping regions.
  par(fig = c(0, 1, 0, 1), mar = rep(0, 4), new = TRUE, xpd = NA)
  plot.new()
  plot.window(c(0, 1), c(0, 1))
  text(0.5, 0.973, titles[kind], font = 2, cex = 1.55)
  text(centers[1L], 0.900, "True spectrum", font = 2, cex = 1.06)
  for (i in seq_len(nrow(data$metadata))) {
    row <- data$metadata[i, ]
    text(centers[i + 1L], 0.915,
         paste0("CV estimate: T = ", format(row$Tlen, big.mark = ",")),
         font = 2, cex = 1.06)
    text(centers[i + 1L], 0.883,
         sprintf("B = %d, K = %d, N = %d", row$B, row$K, row$N), cex = 0.98)
  }
  text(0.013, 0.4825, "Frequency (cycles/observation)", srt = 90, cex = 0.98)
  for (center in centers) text(center, 0.045, "Normalized time u = t/T", cex = 0.94)
  text(0.5, 0.012, paste0("First prespecified paired replicate, seed ", data$seed, ". ", foot),
       cex = 0.80, col = "#444444")
  invisible(NULL)
}

plot_cv_spectra <- function(results_dir = file.path(.cv_spectra_dir, "results"),
                            figures_dir = file.path(.cv_spectra_dir, "figures"),
                            verify_cv = FALSE) {
  data <- cv_spectra_data(results_dir, verify_cv = verify_cv)
  dir.create(figures_dir, recursive = TRUE, showWarnings = FALSE)
  stems <- c(power = "spectra_power", real = "spectra_cross_real",
             imaginary = "spectra_cross_imaginary", coherence = "spectra_coherence")
  files <- character()
  for (kind in names(stems)) for (extension in c("png", "pdf")) {
    path <- file.path(figures_dir, paste0(stems[kind], ".", extension))
    if (extension == "png") {
      png(path, width = 12.6, height = 8.9, units = "in", res = 180,
          type = if (capabilities("cairo")) "cairo" else getOption("bitmapType"))
    } else if (capabilities("cairo")) {
      cairo_pdf(path, width = 12.6, height = 8.9, family = "sans")
    } else {
      pdf(path, width = 12.6, height = 8.9, useDingbats = FALSE,
          title = gsub("_", " ", stems[kind]), family = "Helvetica")
    }
    tryCatch(cv_spectra_draw(data, kind), finally = dev.off())
    files <- c(files, path)
  }
  metadata_path <- file.path(figures_dir, "spectra_example_metadata.csv")
  write.csv(data$metadata, metadata_path, row.names = FALSE)
  invisible(list(files = c(files, metadata_path), metadata = data$metadata))
}

if (sys.nframe() == 0L) {
  args <- commandArgs(trailingOnly = TRUE)
  if (length(args) > 3L) stop("Usage: Rscript cv/plot_spectra.R [results_directory] [figures_directory] [TRUE|FALSE]")
  results_dir <- if (length(args) >= 1L) args[1L] else file.path(.cv_spectra_dir, "results")
  figures_dir <- if (length(args) >= 2L) args[2L] else file.path(.cv_spectra_dir, "figures")
  verify_cv <- FALSE
  if (length(args) >= 3L) {
    if (!toupper(args[3L]) %in% c("TRUE", "FALSE")) stop("The third argument must be TRUE or FALSE.")
    verify_cv <- toupper(args[3L]) == "TRUE"
  }
  result <- plot_cv_spectra(results_dir, figures_dir, verify_cv)
  print(result$metadata, row.names = FALSE)
  cat(paste(result$files, collapse = "\n"), "\n")
}
