#!/usr/bin/env Rscript
# Real-data analysis for Section 4.2 (SDSS galaxy spectra, 3800-4200 Angstrom).
# Run: Rscript scripts/real_data/sdss_blue/real_data_sdss_blue.R [plots|diagnostics]
# Or in R: source("scripts/real_data/sdss_blue/real_data_sdss_blue.R"); main()

sdss_root <- local({
  script <- if (sys.nframe() == 0L) {
    sub("^--file=", "", grep("^--file=", commandArgs(), value = TRUE)[1L])
  } else {
    tryCatch(dynGet("ofile"), error = function(e) NA_character_)
  }
  if (!is.na(script) && file.exists(script)) {
    normalizePath(file.path(dirname(script), "../../.."))
  } else {
    normalizePath(getwd())
  }
})

sdss_quartile_colors <- c("#0072B2", "#009E73", "#E69F00", "#D55E00")

# Data loading and core computations -----------------------------------------

read_sdss_blue <- function(data_dir) {
  input_file <- file.path(data_dir, "sdss_blue_input.csv.gz")
  X <- as.matrix(read.csv(input_file, check.names = FALSE))
  storage.mode(X) <- "double"
  wavelength <- as.numeric(sub("^lambda_", "", colnames(X)))
  original_rows <- scan(file.path(data_dir, "sdss_blue_retained_rows.txt"),
                        comment.char = "#", quiet = TRUE)
  list(X = X, wavelength = wavelength, original_rows = original_rows,
       input_file = input_file)
}

spectral_inference <- function(K, B, r_max, level, seed, out_dir, helpers) {
  set.seed(seed)
  message("Running ", B, " Uniform(0,2) multiplier bootstrap replications ",
          "(sigma_w = 1/sqrt(3))...")
  boot <- helpers$bootstrap_eigen_serial(K, r_max = r_max, B = B, w_sampler = "unif")
  ci <- helpers$construct_ci_from_bootstrap(boot, level = level)
  eigenvalue_ci <- data.frame(
    index = seq_len(r_max), eigenvalue = ci$estimate,
    lower = ci$ci[, "lower"], upper = ci$ci[, "upper"],
    level = level, B = B, row.names = NULL
  )

  # Evaluate adjacent ratios on the same joint bootstrap draws.
  numerator <- seq_len(r_max - 1L)
  ratio_results <- lapply(numerator, function(j) {
    ratio_ci <- helpers$construct_ci_from_bootstrap(
      boot, level = level, f = function(x) x[j] / x[j + 1L]
    )
    list(
      interval = data.frame(
        target = paste0("gamma", j, "_over_gamma", j + 1L),
        numerator = j, denominator = j + 1L, estimate = ratio_ci$estimate,
        lower = unname(ratio_ci$ci["lower"]), upper = unname(ratio_ci$ci["upper"]),
        level = level, B = B
      ),
      draws = ratio_ci$r_boot
    )
  })
  ratio_ci <- do.call(rbind, lapply(ratio_results, `[[`, "interval"))
  ratio_draws <- do.call(cbind, lapply(ratio_results, `[[`, "draws"))
  colnames(ratio_draws) <- paste0("ratio", numerator, numerator + 1L)

  spectral_ci <- rbind(
    data.frame(target = paste0("gamma", eigenvalue_ci$index),
               estimate = eigenvalue_ci$eigenvalue,
               lower = eigenvalue_ci$lower, upper = eigenvalue_ci$upper,
               level = level, B = B),
    ratio_ci[, c("target", "estimate", "lower", "upper", "level", "B")]
  )

  write.csv(eigenvalue_ci, file.path(out_dir, "eigenvalue_ci.csv"), row.names = FALSE)
  write.csv(ratio_ci, file.path(out_dir, "ratio_ci.csv"), row.names = FALSE)
  write.csv(spectral_ci, file.path(out_dir, "spectral_ci.csv"), row.names = FALSE)
  write.csv(data.frame(replication = seq_len(B), boot$r_boot, w_bar = boot$w_bar_boot),
            file.path(out_dir, "bootstrap_draws.csv"), row.names = FALSE)
  write.csv(data.frame(replication = seq_len(B), ratio_draws),
            file.path(out_dir, "bootstrap_ratio_draws.csv"), row.names = FALSE)
  print(spectral_ci, digits = 8, row.names = FALSE)
  list(bootstrap = boot, intervals = eigenvalue_ci,
       ratio_intervals = ratio_ci, spectral_intervals = spectral_ci,
       ratio_draws = ratio_draws)
}

# Narrow 4000 A break index Dn(4000) (Balogh et al. 1999):
# ratio of mean F_nu on [4000, 4100] A to [3850, 3950] A, with F_nu ~ lambda^2 * F_lambda.
compute_dn4000 <- function(X, wavelength) {
  fnu <- sweep(X, 2, wavelength^2, "*")
  band_mean <- function(a, b) {
    grid <- c(a, wavelength[wavelength > a & wavelength < b], b)
    apply(fnu, 1, function(y) {
      values <- approx(wavelength, y, xout = grid, ties = "ordered")$y
      sum(diff(grid) * (head(values, -1) + tail(values, -1)) / 2) / (b - a)
    })
  }
  blue <- band_mean(3850, 3950)
  red <- band_mean(4000, 4100)
  index <- rep(NA_real_, nrow(X))
  valid <- is.finite(blue) & blue > 0 & is.finite(red)
  index[valid] <- red[valid] / blue[valid]
  valid <- valid & is.finite(index)
  list(index = index, valid = valid, blue = blue, red = red)
}

# Kernel embedding coordinates c_ij = sqrt(lambda_j(K)) * u_ij = sqrt(n * gamma_hat_j) * u_ij.
compute_kpca <- function(K, original_rows, n_components = 7L) {
  eig <- RSpectra::eigs_sym(K, k = n_components, which = "LA",
                            opts = list(tol = 1e-10, retvec = TRUE,
                                        initvec = rep(1, nrow(K))))
  ord <- order(eig$values, decreasing = TRUE)
  values <- eig$values[ord]
  vectors <- eig$vectors[, ord, drop = FALSE]
  residual <- sqrt(colSums((K %*% vectors - sweep(vectors, 2, values, "*"))^2)) / nrow(K)

  # Fix eigenvector signs deterministically by the largest-magnitude entry.
  anchor <- vapply(seq_len(n_components), function(j) which.max(abs(vectors[, j])), integer(1))
  signs <- sign(vectors[cbind(anchor, seq_len(n_components))])
  vectors <- sweep(vectors, 2, signs, "*")
  coordinates <- sweep(vectors, 2, sqrt(values), "*")
  colnames(coordinates) <- paste0("coordinate", seq_len(n_components))

  list(coordinates = coordinates, eigenvectors = vectors,
       eigenvalues = values / nrow(K), residual = residual,
       sign_anchor_original_row = original_rows[anchor])
}

dn4000_quartiles <- function(dn) {
  breaks <- as.numeric(quantile(dn$index[dn$valid], probs = seq(0, 1, 0.25)))
  group <- cut(dn$index, breaks, include.lowest = TRUE, labels = paste0("Q", 1:4))
  list(breaks = breaks, group = group)
}

# Plotting and output helpers ------------------------------------------------

save_ratio_ci_plot <- function(ratio_ci, out_dir,
                               prefix = "eigenvalue_ratio_ci_",
                               formats = c("pdf", "png")) {
  draw_ratio <- function(dat) {
    par(mar = c(2.1, 3.4, 0.8, 0.7), mgp = c(2.4, 0.6, 0), las = 1, tcl = -0.25)
    j <- dat$numerator
    y <- c(dat$estimate, dat$lower, dat$upper)
    if (min(j) == 4L) y <- c(1, y)
    limits <- extendrange(y, f = 0.15)
    plot(j, dat$estimate, type = "n", xaxt = "n", yaxs = "i",
         xlim = range(j) + c(-0.5, 0.5), ylim = limits, xlab = "", ylab = "")
    ticks <- pretty(limits, n = 5)
    abline(h = ticks[ticks >= limits[1] & ticks <= limits[2]], col = "#EEEEEE", lwd = 0.6)
    axis(1, at = j, labels = j)
    arrows(j, dat$lower, j, dat$upper, angle = 90, code = 3,
           length = 0.055, lwd = 1.2, col = "#246A8D")
    points(j, dat$estimate, pch = 21, bg = "#246A8D", col = "white", lwd = 0.4, cex = 0.7)
    text(j, dat$upper + 0.045 * diff(limits),
         labels = sprintf("[%.3f, %.3f]", dat$lower, dat$upper), cex = 0.8, col = "#444444")
    box(col = "#777777")
  }

  groups <- list(j1_3 = 1:3, j4_6 = 4:6)
  for (name in names(groups)) {
    dat <- ratio_ci[ratio_ci$numerator %in% groups[[name]], , drop = FALSE]
    for (format in formats) {
      file <- file.path(out_dir, paste0(prefix, name, ".", format))
      if (format == "pdf") {
        pdf(file, 3.3, 2.8, family = "serif", pointsize = 10, useDingbats = FALSE)
      } else {
        png(file, 3.3, 2.8, units = "in", res = 220, family = "serif", pointsize = 10)
      }
      tryCatch(draw_ratio(dat), finally = dev.off())
    }
  }
}

save_sdss_coordinate_panel <- function(dn, kpca, correlations, out_dir,
                                       name = "kpca123456_dn4000",
                                       formats = c("pdf", "png"),
                                       group = dn4000_quartiles(dn)$group) {
  good <- dn$valid
  point_colors <- adjustcolor(sdss_quartile_colors[group[good]], alpha.f = 0.4)
  rows <- match(1:6, correlations$component)

  for (format in formats) {
    file <- file.path(out_dir, paste0(name, ".", format))
    if (format == "pdf") {
      pdf(file, 7, 7.4, family = "serif", pointsize = 10, useDingbats = FALSE)
    } else {
      png(file, 7, 7.4, units = "in", res = 180, family = "serif", pointsize = 10)
    }
    tryCatch({
      par(mfrow = c(3, 2), mar = c(3.0, 3.6, 2.1, 0.6),
          oma = c(0.1, 0.1, 0.1, 0.1), mgp = c(2.0, 0.55, 0),
          las = 1, tcl = -0.25)
      for (j in 1:6) {
        plot(dn$index[good], kpca$coordinates[good, j], pch = 16, cex = 0.35,
             col = point_colors,
             xlab = expression(D[n](4000)), ylab = bquote(c[.(j)]),
             main = paste("Coordinate", j), cex.main = 1, font.main = 1)
        legend("topleft", legend = sprintf("r = %.4f", correlations$pearson_r[rows[j]]),
               bty = "o", box.col = NA, bg = "white", cex = 0.85, inset = c(0.01, 0))
        box(col = "#777777")
      }
    }, finally = dev.off())
  }
}

save_sdss_paper_outputs <- function(root, inference, dn, kpca, correlations, out_dir) {
  figure_dir <- file.path(dirname(root), "paper/figures/real_data")
  if (dir.exists(figure_dir)) {
    save_ratio_ci_plot(inference$ratio_intervals, figure_dir,
                       prefix = "sdss_ratio_", formats = "pdf")
    save_sdss_coordinate_panel(dn, kpca, correlations, figure_dir,
                               name = "sdss_coordinates_dn4000", formats = "pdf")
  }
}

save_sdss_plots <- function(X, wavelength, dn, kpca, correlations, group, breaks, out_dir) {
  good <- dn$valid
  point_colors <- adjustcolor(sdss_quartile_colors[group[good]], alpha.f = 0.35)
  rows <- match(1:6, correlations$component)
  group_n <- as.integer(table(group))
  mean_spectra <- sapply(levels(group), function(g) {
    colMeans(X[which(group == g), , drop = FALSE])
  })

  draw_spectra <- function() {
    yr <- range(mean_spectra)
    plot(range(wavelength), yr, type = "n",
         xlab = "Rest-frame wavelength (Angstrom)",
         ylab = "Mean L2-normalized flux (F-lambda)",
         main = "Mean spectra by approximate Dn4000 quartile")
    rect(3850, yr[1], 3950, yr[2], col = "#0072B212", border = NA)
    rect(4000, yr[1], 4100, yr[2], col = "#D55E0012", border = NA)
    abline(v = 4000, lty = 3, col = "grey55")
    matlines(wavelength, mean_spectra, col = sdss_quartile_colors, lty = 1:4, lwd = 2)
    legend("topleft", legend = sprintf("Q%d: %.2f-%.2f (n=%d)",
           1:4, breaks[1:4], breaks[2:5], group_n),
           col = sdss_quartile_colors, lty = 1:4, lwd = 2, bty = "n", cex = 0.76)
  }

  draw_scatter <- function(j) {
    row <- rows[j]
    plot(dn$index[good], kpca$coordinates[good, j], pch = 16, cex = 0.5,
         col = point_colors,
         xlab = "Approximate Dn4000", ylab = paste("Kernel coordinate", j),
         main = paste("Kernel component", j, "versus Dn4000"))
    legend("topleft", legend = sprintf("n = %d; r = %.4f; |r| = %.4f",
           correlations$n_valid[row], correlations$pearson_r[row],
           correlations$abs_pearson_r[row]), bty = "n", cex = 0.8)
  }

  save_dn4000_panel <- function(name, components = integer(0), width = 7, height = 5,
                                layout = NULL, spectra = FALSE) {
    for (format in c("pdf", "png")) {
      file <- file.path(out_dir, paste0(name, ".", format))
      if (format == "pdf") pdf(file, width, height)
      else png(file, width, height, units = "in", res = 180)
      tryCatch({
        if (!is.null(layout)) par(mfrow = layout, cex.main = 0.9)
        par(mar = c(4.5, 4.5, 3, 1))
        if (spectra) draw_spectra()
        for (j in components) draw_scatter(j)
      }, finally = dev.off())
    }
  }

  save_dn4000_panel("mean_spectra_dn4000", spectra = TRUE)
  save_dn4000_panel("kpca123_dn4000", 1:3, 16, 5, c(1, 3))
  for (j in 4:6) save_dn4000_panel(paste0("kpca", j, "_dn4000"), j)
  save_dn4000_panel("kpca1234_dn4000", 1:4, 12, 10, c(2, 2))
  save_sdss_coordinate_panel(dn, kpca, correlations, out_dir, group = group)
  save_dn4000_panel("sdss_blue_interpretation", 1:3, 13, 10, c(2, 2), spectra = TRUE)

  write.csv(data.frame(wavelength = wavelength, mean_spectra),
            file.path(out_dir, "plot_mean_spectra.csv"), row.names = FALSE)
  write.csv(data.frame(quartile = levels(group), lower = breaks[1:4],
                       upper = breaks[2:5], n = group_n),
            file.path(out_dir, "plot_groups.csv"), row.names = FALSE)
}

save_dn4000_analysis <- function(data, dn, kpca, out_dir) {
  X <- data$X
  correlation_components <- seq_len(6L)
  correlations <- data.frame(
    component = correlation_components,
    eigenvalue = kpca$eigenvalues[correlation_components], n = nrow(X),
    n_valid = sum(dn$valid),
    pearson_r = vapply(correlation_components, function(j) {
      cor(kpca$coordinates[dn$valid, j], dn$index[dn$valid])
    }, numeric(1)),
    eigenpair_residual = kpca$residual[correlation_components],
    sign_anchor_original_row = kpca$sign_anchor_original_row[correlation_components]
  )
  correlations$abs_pearson_r <- abs(correlations$pearson_r)
  quartiles <- dn4000_quartiles(dn)

  write.csv(data.frame(original_row = data$original_rows,
                       approx_Dn4000 = dn$index, valid_Dn4000 = dn$valid,
                       blue_mean_Fnu = dn$blue, red_mean_Fnu = dn$red,
                       kpca$coordinates, quartile = quartiles$group),
            file.path(out_dir, "kpca_coordinates.csv"), row.names = FALSE)
  write.csv(correlations, file.path(out_dir, "kpca_dn4000_correlations.csv"), row.names = FALSE)
  saveRDS(list(kpca = kpca, dn4000 = dn, correlations = correlations,
               original_rows = data$original_rows,
               retained_components = seq_len(ncol(kpca$coordinates)),
               correlation_components = correlation_components,
               coordinate_definition = "sqrt(lambda_j(K)) * u_j; uncentered K"),
          file.path(out_dir, "kpca_dn4000.rds"))
  print(correlations, digits = 8, row.names = FALSE)
  save_sdss_plots(X, data$wavelength, dn, kpca, correlations,
                  quartiles$group, quartiles$breaks, out_dir)
  invisible(correlations)
}

save_first_component_similarity_plot <- function(dat, out_dir) {
  for (format in c("pdf", "png")) {
    file <- file.path(out_dir, paste0("kpca1_kernel_similarity.", format))
    if (format == "pdf") pdf(file, 7, 5)
    else png(file, 7, 5, units = "in", res = 180)
    tryCatch({
      par(mar = c(4.4, 4.7, 3.6, 1), mgp = c(2.9, 0.7, 0), las = 1, tcl = -0.25)
      plot(dat$mean_kernel_similarity, dat$coordinate1, type = "n",
           xlab = expression("Mean kernel similarity " * s[i]),
           ylab = "First kernel spectral coordinate",
           main = "First kernel spectral coordinate versus mean kernel similarity",
           cex.main = 0.95, font.main = 1)
      abline(lm(coordinate1 ~ mean_kernel_similarity, data = dat),
             lty = 2, lwd = 1.2, col = "#777777")
      points(dat$mean_kernel_similarity, dat$coordinate1,
             pch = 16, cex = 0.45, col = adjustcolor("#246A8D", alpha.f = 0.35))
      legend("topleft", bty = "n", cex = 0.85,
             legend = c(sprintf("n = %d; Pearson r = %.4f; Spearman rho = %.4f",
                                nrow(dat), cor(dat$coordinate1, dat$mean_kernel_similarity),
                                cor(dat$coordinate1, dat$mean_kernel_similarity,
                                    method = "spearman")),
                        "Dashed line: linear fit"))
    }, finally = dev.off())
  }
}

save_first_component_diagnostics <- function(K, kpca, dn, original_rows, out_dir) {
  z1 <- kpca$coordinates[, 1]
  mean_similarity <- rowMeans(K)
  summary <- data.frame(
    n = nrow(K),
    coordinate1_mean_kernel_pearson = cor(z1, mean_similarity),
    coordinate1_mean_kernel_spearman = cor(z1, mean_similarity, method = "spearman"),
    first_eigenvector_constant_alignment = sum(kpca$eigenvectors[, 1])^2 / nrow(K),
    kernel_mean_projection_fraction = mean(z1)^2 / mean(K),
    coordinate1_dn4000_pearson = cor(z1[dn$valid], dn$index[dn$valid])
  )
  write.csv(summary, file.path(out_dir, "kpca1_kernel_similarity_summary.csv"), row.names = FALSE)
  per_spectrum <- data.frame(original_row = original_rows, coordinate1 = z1,
                             mean_kernel_similarity = mean_similarity,
                             approx_Dn4000 = dn$index, valid_Dn4000 = dn$valid)
  write.csv(per_spectrum, file.path(out_dir, "kpca1_kernel_similarity.csv"), row.names = FALSE)
  save_first_component_similarity_plot(per_spectrum, out_dir)
  print(summary, digits = 8, row.names = FALSE)
  invisible(summary)
}

# Entry points ---------------------------------------------------------------

read_saved_sdss <- function(root) {
  out_dir <- file.path(root, "output/real_data/sdss_blue")
  inference <- readRDS(file.path(out_dir, "inference.rds"))
  saved <- readRDS(file.path(out_dir, "kpca_dn4000.rds"))
  data <- read_sdss_blue(file.path(root, "data/sdss_blue"))
  list(out_dir = out_dir, data = data, inference = inference,
       kpca = saved$kpca, dn4000 = saved$dn4000)
}

refresh_sdss_outputs <- function(root = sdss_root) {
  with(read_saved_sdss(root), {
    dn <- compute_dn4000(data$X, data$wavelength)
    save_ratio_ci_plot(inference$ratio_intervals, out_dir)
    correlations <- save_dn4000_analysis(data, dn, kpca, out_dir)
    save_sdss_paper_outputs(root, inference, dn, kpca, correlations, out_dir)
    message("Refreshed plots and coordinate associations in ", out_dir)
    invisible(list(inference = inference, kpca = kpca, correlations = correlations))
  })
}

refresh_sdss_diagnostics <- function(root = sdss_root) {
  with(read_saved_sdss(root), {
    helpers <- new.env(parent = environment())
    source(file.path(root, "R", "kernel_builders.R"), local = helpers)
    K <- helpers$make_K_builder(kernel = "gaussian", h = inference$settings$h)(data$X)
    save_first_component_diagnostics(K, kpca, dn4000, data$original_rows, out_dir)
  })
}

main <- function(root = sdss_root, B = 1000L, r_max = 7L,
                 level = 0.95, seed = 20260927L) {
  B <- as.integer(B)
  r_max <- as.integer(r_max)
  n_components <- 7L
  if (!requireNamespace("RSpectra", quietly = TRUE)) {
    stop("Package 'RSpectra' is required for the SDSS analysis.", call. = FALSE)
  }

  helpers <- new.env(parent = environment())
  for (f in c("kernel_builders.R", "eigen_utils.R", "bootstrap.R", "confidence_intervals.R")) {
    source(file.path(root, "R", f), local = helpers)
  }

  data_dir <- file.path(root, "data/sdss_blue")
  out_dir <- file.path(root, "output/real_data/sdss_blue")
  dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

  data <- read_sdss_blue(data_dir)
  X <- data$X
  message("Computing uncentered Gaussian kernel: n=", nrow(X), ", p=", ncol(X))
  K <- helpers$make_K_builder(kernel = "gaussian", alpha = 0.5)(X)
  h <- attr(K, "h")

  # 1. Marginal 95% CIs for leading eigenvalues and adjacent ratios at fixed h_hat.
  inference <- spectral_inference(K, B, r_max, level, seed, out_dir, helpers)
  inference$settings <- list(
    n = nrow(X), p = ncol(X), h = h, kernel = "gaussian", centered = FALSE,
    diagonal_retained = TRUE, B = B, r_max = r_max, level = level,
    seed = seed, multiplier = "unif", multiplier_distribution = "Uniform(0,2)",
    sigma_w = inference$bootstrap$sigma_w, bandwidth_fixed_in_bootstrap = TRUE,
    input_md5 = unname(tools::md5sum(data$input_file))
  )
  saveRDS(inference, file.path(out_dir, "inference.rds"))
  save_ratio_ci_plot(inference$ratio_intervals, out_dir)

  # 2. Kernel embedding coordinates, Dn(4000) associations, and first-coordinate diagnostics.
  dn <- compute_dn4000(X, data$wavelength)
  kpca <- compute_kpca(K, data$original_rows, n_components = n_components)
  correlations <- save_dn4000_analysis(data, dn, kpca, out_dir)
  diagnostics <- save_first_component_diagnostics(K, kpca, dn, data$original_rows, out_dir)
  save_sdss_paper_outputs(root, inference, dn, kpca, correlations, out_dir)
  message("Saved SDSS results to ", out_dir)
  invisible(list(inference = inference, kpca = kpca, correlations = correlations,
                 first_component_diagnostics = diagnostics))
}

if (sys.nframe() == 0L) {
  args <- commandArgs(trailingOnly = TRUE)
  if (!length(args)) main()
  else if (identical(args, "plots")) refresh_sdss_outputs()
  else if (identical(args, "diagnostics")) refresh_sdss_diagnostics()
  else stop("Usage: Rscript real_data_sdss_blue.R [plots|diagnostics]")
}
