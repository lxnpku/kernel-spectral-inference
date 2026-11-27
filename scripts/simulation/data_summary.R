# Summarize saved simulation CSVs into coverage tables and diagnostic figures.
# Run from the project root: Rscript scripts/simulation/data_summary.R
# To load without running: options(kpca.summary.autorun = FALSE); source("scripts/simulation/data_summary.R")

code_dir <- local({
  script <- if (sys.nframe() == 0L) {
    sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)[1L])
  } else {
    tryCatch(dynGet("ofile"), error = function(e) NA_character_)
  }
  if (!is.na(script) && file.exists(script)) {
    normalizePath(file.path(dirname(script), "../.."))
  } else {
    normalizePath(getwd())
  }
})

source(file.path(code_dir, "scripts/simulation/define_settings.R"), local = TRUE)

base_out <- file.path(code_dir, "output/simulation")
summary_out <- base_out
paper_statistics <- c("eig_1", "sum123", "gap_ratio")
coverage_levels <- c(0.90, 0.95)
coverage_statistics <- c(paste0("eig", 1:5), "sum123", "ratio12", "ratio23", "gapratio")

design <- do.call(rbind, lapply(settings, function(s) {
  data.frame(model = s$x_model, sigma = s$noise_sigma, n = s$n, p = s$ambient_dim)
}))
models <- unique(design$model)
noise_levels <- sort(unique(design$sigma))
design$group <- file.path(design$model, paste0("sigma_", design$sigma))
design$folder <- file.path(design$group, paste0("n_", design$n))
design$prefix <- sprintf("setting%d_%s_n%s_sigma%s",
                         seq_len(nrow(design)), design$model, design$n, design$sigma)

statistic_titles <- expression(
  eig_1 = gamma[1](hat(h)), eig_2 = gamma[2](hat(h)), eig_3 = gamma[3](hat(h)),
  eig_4 = gamma[4](hat(h)), eig_5 = gamma[5](hat(h)),
  sum123 = sum(gamma[j](hat(h)), j == 1, 3),
  ratio12 = gamma[1](hat(h)) / gamma[2](hat(h)),
  ratio23 = gamma[2](hat(h)) / gamma[3](hat(h)),
  gap_ratio = (gamma[1](hat(h)) - gamma[2](hat(h))) / (gamma[2](hat(h)) - gamma[3](hat(h)))
)

with_pdf <- function(file, width, height, code, family = "Helvetica", pointsize = 12) {
  grDevices::pdf(file, width = width, height = height, family = family,
                 pointsize = pointsize, useDingbats = FALSE)
  on.exit(grDevices::dev.off())
  force(code)
}

read_result <- function(id, type, suffix) {
  filename <- sprintf("%s_%s_%s.csv", design$prefix[id], type, suffix)
  read.csv(file.path(base_out, design$folder[id], filename),
           row.names = 1, check.names = FALSE)
}

# Coverage tables and curves -------------------------------------------------

read_coverage_data <- function() {
  read_rates <- function(id, type) {
    rates <- read_result(id, type, "coverage")
    levels <- as.numeric(sub("^level_", "", rownames(rates)))
    rates[match(coverage_levels, levels), , drop = FALSE]
  }
  rows <- list()
  ids <- order(match(design$model, models), design$sigma, design$n)
  for (id in ids) {
    rates <- cbind(read_rates(id, "eig"), read_rates(id, "fun"))
    names(rates) <- gsub("_", "", names(rates))
    for (i in seq_along(coverage_levels)) {
      level <- coverage_levels[i]
      rate <- as.numeric(rates[i, coverage_statistics])
      rows[[length(rows) + 1L]] <- data.frame(
        model = design$model[id], sigma = design$sigma[id], n = design$n[id],
        statistic = coverage_statistics, nominal = level,
        coverage_percent = 100 * rate, deviation_pp = 100 * (rate - level)
      )
    }
  }
  do.call(rbind, rows)
}

write_coverage_table <- function(group, coverage) {
  # Population average value ("Avg Val" in Tables S1-S9) is taken at n = 2000.
  id <- which(design$group == group & design$n == 2000)
  truth <- cbind(read_result(id, "eig", "truth"), read_result(id, "fun", "truth"))
  names(truth) <- gsub("_", "", names(truth))
  truth <- truth[order(names(truth))]
  tab <- data.frame(name = names(truth), row.names = NULL,
                    true_value = vapply(truth, mean, numeric(1), na.rm = TRUE))

  dat <- coverage[coverage$model == design$model[id] & coverage$sigma == design$sigma[id], ]
  for (level in coverage_levels) {
    for (n in sort(unique(dat$n))) {
      values <- dat[dat$nominal == level & dat$n == n, ]
      column <- paste0("cover", 100 * level, "_n", n)
      tab[[column]] <- values$coverage_percent[match(tab$name, values$statistic)]
    }
  }
  out_dir <- file.path(summary_out, group)
  dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
  write.csv(tab, file.path(out_dir, "coverage_table_merged.csv"), row.names = FALSE)
  invisible(tab)
}

# Diagnostic plots (Figure 1) ------------------------------------------------

read_plot_data <- function(setting_id) {
  result <- list()
  sqrt_n <- sqrt(design$n[setting_id])
  for (type in c("eig", "fun")) {
    estimate <- read_result(setting_id, type, "estimates")
    truth <- read_result(setting_id, type, "truth")[rownames(estimate), names(estimate), drop = FALSE]
    u_val <- read_result(setting_id, type, "u_values")[rownames(estimate), names(estimate), drop = FALSE]
    for (statistic in names(estimate)) {
      result[[statistic]] <- list(
        statistic = statistic,
        error = sqrt_n * (estimate[[statistic]] - truth[[statistic]]),
        u_value = u_val[[statistic]]
      )
    }
  }
  result
}

draw_diagnostic <- function(dat, kind, labels = TRUE) {
  title <- if (labels) statistic_titles[[dat$statistic]] else ""
  if (kind == "density") {
    h <- hist(dat$error, breaks = 30, plot = FALSE)
    d <- density(dat$error, adjust = 1.5)
    plot(h, freq = FALSE, col = "grey85", border = "white",
         xlim = range(h$breaks, d$x), ylim = c(0, 1.08 * max(h$density, d$y)),
         main = title,
         xlab = if (labels) expression(sqrt(n) * (hat(T) - T)) else "",
         ylab = if (labels) "Density" else "")
    lines(d, col = "#2166AC", lwd = 2)
    abline(v = 0, col = "grey35", lty = 2, lwd = 1.2)
    box(bty = "l")
    return(invisible(NULL))
  }

  old_par <- par(pty = "s")
  on.exit(par(old_par), add = TRUE)
  observed <- sort(dat$u_value)
  expected <- (seq_along(observed) - 0.5) / length(observed)
  plot(expected, observed, type = "p", xlim = c(0, 1), ylim = c(0, 1), asp = 1,
       pch = 16, cex = 0.15, col = "#2166AC",
       main = title,
       xlab = if (labels) "Uniform theoretical quantiles" else "",
       ylab = if (labels) "Observed U-value quantiles" else "",
       xaxs = "i", yaxs = "i", bty = "l")
  abline(0, 1, col = "grey35", lty = 2, lwd = 1.2)
}

plot_one_setting <- function(setting_id) {
  setting <- design[setting_id, ]
  dat <- read_plot_data(setting_id)
  out_dir <- file.path(summary_out, setting$folder, "plots")
  dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
  prefix <- file.path(out_dir, setting$prefix)
  heading <- with(setting, sprintf("%s: n = %s, p = %s, sigma = %s", model, n, p, sigma))
  kinds <- c("density", "qq_u")

  files <- character()
  for (statistic in names(dat)) for (kind in kinds) {
    file <- sprintf("%s_%s_%s.pdf", prefix, kind, statistic)
    with_pdf(file, 5.5, 4.5, {
      par(mar = c(4.5, 4.5, 3, 1), oma = c(0, 0, 1.5, 0), las = 1)
      draw_diagnostic(dat[[statistic]], kind)
      mtext(heading, side = 3, outer = TRUE, cex = 0.85)
    })
    files <- c(files, file)
  }

  columns <- length(paper_statistics)
  file <- paste0(prefix, "_density_qq_u_panel.pdf")
  with_pdf(file, 4.2 * columns, 7.5, {
    par(mfrow = c(2, columns), mar = c(4.3, 4.3, 3, 1),
        oma = c(0, 0, 2, 0), las = 1, cex = 0.9)
    for (kind in kinds) for (statistic in paper_statistics) {
      draw_diagnostic(dat[[statistic]], kind)
    }
    mtext(heading, side = 3, outer = TRUE, cex = 1)
  })
  files <- c(files, file)

  # Unlabeled panels for Figure 1 (Torus, n = 1000, sigma = 0.5).
  paper <- character()
  if (with(setting, model == "Torus" && n == 1000 && sigma == 0.5)) {
    for (statistic in paper_statistics) for (kind in kinds) {
      file <- sprintf("%s_%s_%s_latex.pdf", prefix, kind, statistic)
      with_pdf(file, 3.6, 3.3, {
        par(mar = c(2.3, 3.3, 0.5, 0.4), mgp = c(1.8, 0.55, 0),
            las = 1, cex.axis = 1.1, tcl = -0.25)
        draw_diagnostic(dat[[statistic]], kind, labels = FALSE)
      })
      paper <- c(paper, file)
    }
  }
  message("Saved plots for ", heading, " to ", out_dir)
  invisible(list(plots = files, paper_panels = paper))
}

# Coverage curves (Figure 2) -------------------------------------------------

plot_coverage_curves <- function(dat) {
  level <- unique(dat$nominal)
  statistics <- unique(dat$statistic)
  dat$p <- simulation_ambient_dim[match(dat$n, simulation_n_grid)]
  dat$signal_scale <- dat$n^(2 / 3)

  colors <- c("#2166AC", "#D95F02", "#1B7837")
  symbols <- c(16, 17, 15)
  line_types <- c(1, 2, 3)
  limits <- range(dat$coverage_percent, 100 * level)
  ylim <- c(floor(limits[1] - 0.3), ceiling(limits[2] + 0.3))
  nx <- sort(unique(dat$n))

  titles <- statistic_titles
  names(titles) <- gsub("_", "", names(titles))
  titles[["sum123"]] <- quote(S[3])
  titles[["gapratio"]] <- quote(G)

  draw_panel <- function(model, statistic, labels = TRUE) {
    plot(NA_real_, NA_real_, xlim = range(nx), ylim = ylim, xaxt = "n", yaxt = "n",
         xlab = if (labels) "n" else "",
         ylab = if (labels) "Coverage (%)" else "", main = "",
         bty = "l", las = 1, yaxs = "i")
    if (labels) title(main = titles[[statistic]], line = 2, cex.main = 1)
    tick_size <- if (labels) 0.9 else 1.05
    axis(1, at = nx, labels = nx, cex.axis = tick_size)
    axis(2, at = seq(ceiling(ylim[1]), floor(ylim[2]), by = 2), cex.axis = tick_size)
    abline(h = 100 * level, col = "grey60", lty = 2, lwd = 1)
    for (j in seq_along(noise_levels)) {
      d <- dat[dat$model == model & dat$statistic == statistic & dat$sigma == noise_levels[j], ]
      d <- d[order(d$n), ]
      lines(d$n, d$coverage_percent, type = "b", col = colors[j],
            pch = symbols[j], lty = line_types[j], lwd = 1.5, cex = 0.8)
    }
    if (labels) mtext(if (model == "Swissroll") "Swiss roll" else model,
                      side = 3, line = 0.3, cex = 0.85)
  }

  draw_legend <- function() {
    par(mar = rep(0, 4))
    plot.new()
    entries <- as.expression(c(
      lapply(noise_levels, function(sigma) bquote(sigma == .(sigma))),
      list(paste0(100 * level, "% nominal"))
    ))
    legend("center", legend = entries,
           col = c(colors, "grey60"), lty = c(line_types, 2),
           pch = c(symbols, NA_integer_), lwd = c(rep(1.5, length(colors)), 1),
           horiz = TRUE, bty = "n", cex = 0.95, seg.len = 2.3)
  }

  out_dir <- file.path(summary_out, "summary_plots")
  dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
  suffix <- paste0("level", format(level, scientific = FALSE, trim = TRUE))
  panel_file <- file.path(out_dir, paste0("coverage_curves_", suffix, ".pdf"))
  nr <- length(models)
  nc <- length(statistics)

  with_pdf(panel_file, 4.1 * nc, 3.1 * nr + 0.65, {
    layout(rbind(matrix(seq_len(nr * nc), nr, byrow = TRUE), rep(nr * nc + 1, nc)),
           heights = c(rep(1, nr), 0.20))
    par(mar = c(3.8, 4.4, 4.5, 0.8), mgp = c(2.6, 0.7, 0), las = 1)
    for (model in models) for (statistic in statistics) draw_panel(model, statistic)
    draw_legend()
  }, family = "serif")

  single_files <- character()
  paper_panels <- character()
  for (model in models) for (statistic in statistics) {
    prefix <- file.path(out_dir, paste("coverage", model, statistic, suffix, sep = "_"))
    single_file <- paste0(prefix, ".pdf")
    with_pdf(single_file, 5.7, 4.8, {
      layout(matrix(1:2, ncol = 1), heights = c(1, 0.16))
      par(mar = c(3.8, 4.4, 4.5, 0.8), mgp = c(2.6, 0.7, 0), las = 1)
      draw_panel(model, statistic)
      draw_legend()
    }, family = "serif")
    single_files <- c(single_files, single_file)

    paper_file <- paste0(prefix, "_latex.pdf")
    with_pdf(paper_file, 3.6, 2.6, {
      par(mar = c(2.3, 2.4, 0.4, 0.35), mgp = c(1.8, 0.45, 0),
          las = 1, tcl = -0.25)
      draw_panel(model, statistic, labels = FALSE)
    }, family = "serif", pointsize = 14)
    paper_panels <- c(paper_panels, paper_file)
  }

  legend_file <- file.path(out_dir, paste0("coverage_legend_", suffix, "_latex.pdf"))
  with_pdf(legend_file, 10.8, 0.55, draw_legend(), family = "serif", pointsize = 14)
  paper_panels <- c(paper_panels, legend_file)

  csv_file <- file.path(out_dir, paste0("coverage_curves_", suffix, "_data.csv"))
  write.csv(dat, csv_file, row.names = FALSE)
  message("Saved coverage curves: ", panel_file)
  invisible(list(file = panel_file, single_files = single_files,
                 paper_panels = paper_panels, data_file = csv_file, data = dat))
}

run_data_summary <- function() {
  coverage <- read_coverage_data()
  tables <- list()
  for (group in unique(design$group)) {
    tables[[group]] <- write_coverage_table(group, coverage)
    message("Saved coverage table for ", group)
  }

  plots <- list()
  paper_panels <- character()
  for (id in seq_len(nrow(design))) {
    diagnostics <- plot_one_setting(id)
    plots[[as.character(id)]] <- diagnostics$plots
    paper_panels <- c(paper_panels, diagnostics$paper_panels)
  }

  selected <- coverage$nominal == 0.95 & coverage$statistic %in% gsub("_", "", paper_statistics)
  curves <- plot_coverage_curves(coverage[selected, ])
  invisible(list(tables = tables, plots = plots, coverage_curves = curves,
                 paper_panels = paper_panels))
}

if (isTRUE(getOption("kpca.summary.autorun", TRUE))) {
  summary_results <- run_data_summary()
  tabs <- summary_results$tables
}
