# Regenerate the two CV figures from the compact result tables, using base R.
# From the repository root:
#   Rscript cv/plot_results.R cv/results cv/figures
# Sourcing this file defines plot_cv_results() without opening a graphics device.

cv_plot_read <- function(results_dir) {
  read_table <- function(name, required) {
    path <- file.path(results_dir, name)
    if (!file.exists(path)) stop("Missing result file: ", path)
    x <- read.csv(path, stringsAsFactors = FALSE)
    if (!all(required %in% names(x))) stop("Unexpected columns in ", name)
    if (!nrow(x)) stop("Empty result table: ", name)
    x
  }
  runs <- read_table("per_replication.csv", c("Tlen", "seed", "cv_B", "cv_K",
                                             "oracle_B", "oracle_K"))
  candidates <- read_table("mean_candidate_risks.csv",
                          c("Tlen", "B", "K", "mean_risk"))
  summary <- read_table("summary.csv", c("Tlen", "n_rep", "best_fixed_B", "best_fixed_K"))
  lengths <- sort(unique(runs$Tlen))
  if (length(lengths) != 4L) stop("This layout expects the four series lengths in the validation study.")
  B_grid <- c(1, 2, 4, 6, 8, 12, 16, 24, 32, 48, 64, 96)
  K_grid <- c(5, 8, 12, 16, 24, 32, 48, 64, 96)
  if (anyDuplicated(runs[c("Tlen", "seed")]) ||
      anyDuplicated(candidates[c("Tlen", "B", "K")]) ||
      anyDuplicated(summary$Tlen)) stop("Duplicate result rows.")
  if (!identical(sort(summary$Tlen), lengths) ||
      !identical(sort(unique(candidates$Tlen)), lengths)) {
    stop("The three result tables must cover the same series lengths.")
  }
  first_seeds <- sort(runs$seed[runs$Tlen == lengths[1]])
  for (tt in lengths) {
    rr <- runs[runs$Tlen == tt, ]
    cc <- candidates[candidates$Tlen == tt, ]
    ss <- summary[summary$Tlen == tt, ]
    if (!identical(sort(rr$seed), first_seeds) || nrow(rr) != ss$n_rep) {
      stop("Replications must be paired across lengths and match summary.csv.")
    }
    if (any(!is.finite(cc$mean_risk)) || any(!cc$B %in% B_grid) ||
        any(!cc$K %in% K_grid)) stop("Invalid candidate table.")
    key <- paste(cc$B, cc$K)
    for (method in c("cv", "oracle")) {
      selected <- paste(rr[[paste0(method, "_B")]], rr[[paste0(method, "_K")]])
      if (any(!selected %in% key)) stop("A selection is absent from the feasible grid.")
    }
    best <- cc[cc$B == ss$best_fixed_B & cc$K == ss$best_fixed_K, ]
    if (nrow(best) != 1L || abs(best$mean_risk - min(cc$mean_risk)) >
        1e-10 * max(1, abs(min(cc$mean_risk)))) {
      stop("The starred pair does not minimize mean candidate loss.")
    }
  }
  list(runs = runs, candidates = candidates, summary = summary,
       lengths = lengths, B_grid = B_grid, K_grid = K_grid, n = length(first_seeds))
}

cv_plot_star <- function(x, y, size = 0.053, fill = "#E4B945", border = "#182D3D") {
  # Size is a physical radius in inches, identical on PDF and PNG devices.
  rx <- abs(grconvertX(size, "inches", "user") - grconvertX(0, "inches", "user"))
  ry <- abs(grconvertY(size, "inches", "user") - grconvertY(0, "inches", "user"))
  theta <- pi / 2 + seq(0, 9) * pi / 5
  radius <- rep(c(1, 0.43), 5)
  polygon(x + rx * radius * cos(theta), y + ry * radius * sin(theta),
          col = fill, border = border, lwd = 0.9)
}

cv_plot_canvas <- function() {
  par(fig = c(0, 1, 0, 1), mar = rep(0, 4), family = "sans",
      fg = "#182D3D", col.axis = "#182D3D", col.lab = "#182D3D",
      xaxs = "i", yaxs = "i", cex = 1, ps = 11)
  plot.new()
  plot.window(c(0, 1), c(0, 1))
}

cv_plot_joint <- function(data) {
  cv_plot_canvas()
  text(0.5, 0.961, "Joint block and taper selections across series lengths",
       cex = 1.62, font = 2)
  text(0.5, 0.922, sprintf("%d paired replications per length; full candidate grid; common percentage scale", data$n),
       cex = 1.03)
  text(0.5, 0.883, "Occupied cells show count and percentage. Stars mark the empirical best fixed pair.",
       cex = 0.94)
  left <- 0.078
  right <- 0.925
  gap <- 0.020
  width <- (right - left - gap * (length(data$lengths) - 1)) / length(data$lengths)
  top_y <- c(0.800, 0.455)
  # The declared 12 x 9 grid has square cells on a 16 x 9 inch device.
  height <- width * 16 / 9 * length(data$K_grid) / length(data$B_grid)
  labels <- c("CV selection", "Replication oracle")
  for (row in seq_len(2)) {
    text(0.015, top_y[row] - height / 2, labels[row], srt = 90, font = 2, cex = 1.16)
    text(0.042, top_y[row] - height / 2, "Number of tapers, K", srt = 90, cex = 0.91)
  }
  for (column in seq_along(data$lengths)) {
    center <- left + (column - 1) * (width + gap) + width / 2
    text(center, 0.835, paste0("T = ", format(data$lengths[column], big.mark = ",", scientific = FALSE)),
         cex = 1.18)
    text(center, 0.132, "Number of blocks, B", cex = 0.91)
  }
  palette <- colorRampPalette(c("#FFFFFF", "#DCEEF4", "#9FCBDC", "#4A98B5", "#155273"))(101)
  for (j in 0:100) {
    rect(0.940, 0.205 + j / 101 * 0.595, 0.953, 0.205 + (j + 1) / 101 * 0.595,
         col = palette[j + 1], border = palette[j + 1], lwd = 0.3)
  }
  rect(0.940, 0.205, 0.953, 0.800, border = "#182D3D", lwd = 0.7)
  for (pct in seq(0, 100, 20)) {
    yy <- 0.205 + pct / 100 * 0.595
    segments(0.953, yy, 0.956, yy)
    text(0.960, yy, pct, adj = 0, cex = 0.88)
  }
  text(0.991, 0.502, "Selection frequency (%)", srt = 90, cex = 0.95)
  rect(0.165, 0.085, 0.179, 0.102, border = "#B9C2C9", col = "white")
  text(0.187, 0.0935, "Feasible, never selected", adj = 0, cex = 0.88)
  rect(0.370, 0.085, 0.384, 0.102, border = "#B9C2C9", col = "#E5E8EB")
  rect(0.370, 0.085, 0.384, 0.102, border = NA, col = "#AFBBC5", density = 14, angle = 45)
  text(0.392, 0.0935, "Infeasible", adj = 0, cex = 0.88)
  cv_plot_star(0.500, 0.0935, size = 0.061)
  text(0.512, 0.0935, "Empirical best fixed pair (minimum mean loss)", adj = 0, cex = 0.88)
  text(0.5, 0.044, "The replication oracle minimizes known-truth loss within each dataset. The star minimizes average loss across datasets.",
       cex = 0.83)
  text(0.5, 0.019, "The same discrete B and K axes are used in every panel. Feasibility is read from the saved candidate table.",
       cex = 0.83)

  for (row in seq_len(2)) for (column in seq_along(data$lengths)) {
    tt <- data$lengths[column]
    rr <- data$runs[data$runs$Tlen == tt, ]
    cc <- data$candidates[data$candidates$Tlen == tt, ]
    ss <- data$summary[data$summary$Tlen == tt, ]
    method <- c("cv", "oracle")[row]
    counts <- table(factor(rr[[paste0(method, "_B")]], levels = data$B_grid),
                    factor(rr[[paste0(method, "_K")]], levels = data$K_grid))
    x0 <- left + (column - 1) * (width + gap)
    par(fig = c(x0, x0 + width, top_y[row] - height, top_y[row]),
        mar = rep(0, 4), new = TRUE)
    plot.new()
    plot.window(c(0.5, length(data$B_grid) + 0.5), c(0.5, length(data$K_grid) + 0.5))
    key <- paste(cc$B, cc$K)
    for (i in seq_along(data$B_grid)) for (j in seq_along(data$K_grid)) {
      feasible <- paste(data$B_grid[i], data$K_grid[j]) %in% key
      pct <- 100 * counts[i, j] / nrow(rr)
      fill <- if (feasible) palette[1 + round(pct)] else "#E5E8EB"
      rect(i - 0.5, j - 0.5, i + 0.5, j + 0.5, col = fill, border = "#C7CFD6", lwd = 0.45)
      if (!feasible) rect(i - 0.5, j - 0.5, i + 0.5, j + 0.5,
                          col = "#AFBBC5", density = 12, angle = 45, border = NA, lwd = 0.4)
      if (counts[i, j] > 0) {
        pct_text <- if (abs(pct - round(pct)) < 1e-8) sprintf("%.0f%%", pct) else sprintf("%.1f%%", pct)
        label_col <- if (pct >= 60) "white" else "#182D3D"
        text(i - 0.10, j + 0.17, counts[i, j], cex = 0.65, col = label_col)
        text(i, j - 0.22, pct_text, cex = 0.65, col = label_col)
      }
    }
    box(col = "#AFBBC5", lwd = 0.65)
    if (column == 1) axis(2, at = seq_along(data$K_grid), labels = data$K_grid,
                          las = 1, tick = FALSE, line = -0.35, cex.axis = 0.88)
    if (row == 2) axis(1, at = seq_along(data$B_grid), labels = data$B_grid,
                       tick = FALSE, line = -0.35, cex.axis = 0.84)
    cv_plot_star(match(ss$best_fixed_B, data$B_grid) + 0.30,
                 match(ss$best_fixed_K, data$K_grid) + 0.31, size = 0.044)
  }
  invisible(NULL)
}

cv_plot_growth <- function(data) {
  cv_plot_canvas()
  text(0.5, 0.957, "How block and taper choices change with series length", cex = 1.50, font = 2)
  text(0.5, 0.912, sprintf("%d paired replications per length; circle area represents selection frequency", data$n), cex = 1.00)
  text(0.5, 0.866, "Blue circles: CV. Orange rings: replication oracle. Blue bars: CV median and interquartile range.", cex = 0.88)
  x_boxes <- list(c(0.075, 0.475), c(0.568, 0.968))
  y_box <- c(0.245, 0.795)
  blue <- "#267DA3"
  orange <- "#D96C35"
  for (panel in seq_len(2)) {
    variable <- c("B", "K")[panel]
    grid <- if (variable == "B") data$B_grid else data$K_grid
    par(fig = c(x_boxes[[panel]], y_box), mar = rep(0, 4), new = TRUE)
    plot.new()
    plot.window(c(0.60, length(data$lengths) + 0.40),
                range(log2(grid)) + c(-0.10, 0.24))
    abline(h = log2(grid), col = "#E5EAF0", lwd = 0.6)
    axis(2, at = log2(grid), labels = grid, las = 1, tick = FALSE,
         line = -0.35, cex.axis = 0.77)
    axis(1, at = seq_along(data$lengths), labels = format(data$lengths, big.mark = ",", scientific = FALSE),
         tick = FALSE, line = -0.35, cex.axis = 0.84)
    mtext("Series length, T", side = 1, line = 1.65, cex = 0.92)
    mtext(if (variable == "B") "Number of blocks, B" else "Number of tapers, K",
          side = 2, line = 2.1, cex = 0.92)
    best_values <- data$summary[[paste0("best_fixed_", variable)]][match(data$lengths, data$summary$Tlen)]
    lines(seq_along(data$lengths), log2(best_values), lty = 2, lwd = 1.0, col = "#364A59")
    for (i in seq_along(data$lengths)) {
      rr <- data$runs[data$runs$Tlen == data$lengths[i], ]
      for (method in c("cv", "oracle")) {
        values <- rr[[paste0(method, "_", variable)]]
        freq <- table(values)
        is_cv <- method == "cv"
        xx <- i + if (is_cv) -0.13 else 0.13
        points(rep(xx, length(freq)), log2(as.numeric(names(freq))), pch = 21,
               cex = 3.15 * sqrt(as.numeric(freq) / length(values)),
               bg = if (is_cv) adjustcolor(blue, alpha.f = 0.86) else NA,
               col = if (is_cv) blue else orange, lwd = if (is_cv) 0.6 else 1.1)
      }
      q <- log2(as.numeric(quantile(rr[[paste0("cv_", variable)]], c(0.25, 0.5, 0.75), names = FALSE)))
      xx <- i - 0.13
      segments(xx, q[1], xx, q[3], col = blue, lwd = 1.25)
      segments(xx - 0.05, q[c(1, 3)], xx + 0.05, q[c(1, 3)], col = blue, lwd = 1.25)
      segments(xx - 0.12, q[2], xx + 0.12, q[2], col = blue, lwd = 2.2)
      cv_plot_star(i, log2(best_values[i]), size = 0.048)
    }
  }
  par(fig = c(0, 1, 0, 1), mar = rep(0, 4), new = TRUE)
  plot.new()
  plot.window(c(0, 1), c(0, 1))
  points(0.223, 0.132, pch = 21, bg = blue, col = blue, cex = 0.95)
  text(0.238, 0.132, "CV selection", adj = 0, cex = 0.83)
  points(0.398, 0.132, pch = 21, bg = NA, col = orange, cex = 0.95)
  text(0.413, 0.132, "Replication oracle", adj = 0, cex = 0.83)
  segments(0.625, 0.132, 0.659, 0.132, lty = 2, col = "#364A59")
  cv_plot_star(0.642, 0.132, size = 0.048)
  text(0.672, 0.132, "Empirical best fixed pair", adj = 0, cex = 0.83)
  for (i in seq_along(c(0.1, 0.5, 1))) {
    prop <- c(0.1, 0.5, 1)[i]
    xx <- c(0.39, 0.50, 0.61)[i]
    points(xx, 0.086, pch = 21, cex = 3.15 * sqrt(prop), bg = "#C1D8E2", col = "#6B8D9F", lwd = 0.6)
    text(xx, 0.042, paste0(100 * prop, "%"), cex = 0.70)
  }
  text(0.5, 0.012, "Vertical axes use log spacing; horizontal offsets separate methods. These marginal panels do not encode the B-K association.",
       cex = 0.74)
  invisible(NULL)
}

plot_cv_results <- function(results_dir = "cv/results", figures_dir = "cv/figures") {
  data <- cv_plot_read(results_dir)
  dir.create(figures_dir, recursive = TRUE, showWarnings = FALSE)
  specs <- list(joint_selection_distribution = list(width = 16, height = 9, draw = cv_plot_joint),
                marginal_tuning_distributions = list(width = 12.4, height = 5.9, draw = cv_plot_growth))
  files <- character()
  for (name in names(specs)) {
    spec <- specs[[name]]
    for (extension in c("png", "pdf")) {
      path <- file.path(figures_dir, paste0(name, ".", extension))
      if (extension == "png") {
        png(path, width = spec$width, height = spec$height, units = "in", res = 200,
            type = if (capabilities("cairo")) "cairo" else getOption("bitmapType"))
      } else {
        pdf(path, width = spec$width, height = spec$height, useDingbats = FALSE,
            title = gsub("_", " ", name), family = "Helvetica")
      }
      tryCatch(spec$draw(data), finally = dev.off())
      files <- c(files, path)
    }
  }
  invisible(files)
}

if (sys.nframe() == 0L) {
  args <- commandArgs(trailingOnly = TRUE)
  if (length(args) > 2L) stop("Usage: Rscript cv/plot_results.R [results_directory] [figures_directory]")
  script_flag <- grep("^--file=", commandArgs(), value = TRUE)
  script_dir <- if (length(script_flag)) dirname(normalizePath(sub("^--file=", "", script_flag[1]))) else "cv"
  results_dir <- if (length(args) >= 1L) args[1] else file.path(script_dir, "results")
  figures_dir <- if (length(args) >= 2L) args[2] else file.path(script_dir, "figures")
  paths <- plot_cv_results(results_dir, figures_dir)
  cat(paste(paths, collapse = "\n"), "\n")
}
