#' Run one Monte Carlo simulation replication
#'
#' Generates noisy data, selects the bandwidth, runs the mass-corrected
#' bootstrap, evaluates the population target via Nystrom quadrature at the
#' selected bandwidth, and computes confidence intervals and signed U values.
#'
#' @param setting List specifying one simulation setting.
#' @param seed Integer random seed for this replication.
#' @param level_list Vector of confidence levels, e.g. `c(0.90, 0.95)`.
#' @param f_list Optional named list of scalar-valued spectral functionals.
#' @param return_y,return_K,return_boot Logical flags to return intermediate objects.
#'
#' @return A list with `h_used`, `T_hat`, `eigen_truth`, `eigen_ci_by_level`,
#'   `eigen_u_value`, and `functional_results`.
#' @export
run_one_rep <- function(setting,
                        seed,
                        level_list,
                        f_list = NULL,
                        return_y = FALSE,
                        return_K = FALSE,
                        return_boot = FALSE) {
  f_list <- if (is.null(f_list)) list() else f_list
  if (length(f_list) > 0) {
    if (is.null(names(f_list))) names(f_list) <- rep("", length(f_list))
    empty <- names(f_list) == ""
    names(f_list)[empty] <- paste0("f_", which(empty))
  }

  r_max <- as.integer(setting$r_max)
  B <- as.integer(setting$B)
  w_sampler <- if (!is.null(setting$w_sampler)) setting$w_sampler else "exp"
  sigma_w <- setting$sigma_w
  level_names <- paste0("level_", format(level_list, trim = TRUE, scientific = FALSE))

  set.seed(as.integer(seed))
  y <- generate_y(
    n = setting$n,
    model = setting$x_model,
    params = setting$x_params,
    signal = setting$x_signal,
    D = setting$ambient_dim,
    sigma = setting$noise_sigma
  )

  K <- make_K_builder(kernel = setting$kernel, h = setting$h, alpha = setting$alpha)(y)
  h_used <- attr(K, "h")

  boot_out <- bootstrap_eigen_serial(
    K = K, r_max = r_max, B = B, w_sampler = w_sampler, sigma_w = sigma_w
  )
  names(boot_out$T_hat) <- paste0("eig_", seq_along(boot_out$T_hat))

  eig_truth_out <- estimate_eigenvalue_truth(
    model = setting$x_model,
    params = setting$x_params,
    signal = setting$x_signal,
    kernel = setting$kernel,
    h_fixed = h_used,
    r_max = r_max,
    grid_sizes = setting$truth_grid_sizes
  )

  # U_hat = mean(r_b / sigma_w <= T - T_hat); here r_boot = -r_b.
  eig_error <- boot_out$T_hat - eig_truth_out$truth_est
  eig_u_value <- colMeans(
    boot_out$r_boot >= matrix(
      eig_error * boot_out$sigma_w,
      nrow = nrow(boot_out$r_boot),
      ncol = ncol(boot_out$r_boot),
      byrow = TRUE
    )
  )
  names(eig_u_value) <- names(boot_out$T_hat)

  eig_ci <- lapply(level_list, function(lv) {
    construct_ci_from_bootstrap(boot_out = boot_out, level = lv, f = NULL)
  })
  names(eig_ci) <- level_names

  f_results <- lapply(f_list, function(f_one) {
    f_truth_out <- estimate_functional_truth(eig_truth_out, f_one)
    f_boot_out <- bootstrap_apply_f(boot_out, f_one)
    # Functional r_boot is already divided by sigma_w.
    f_u_value <- mean(f_boot_out$r_boot >= f_boot_out$T_hat - f_truth_out$truth_est)
    ci_by_level <- lapply(level_list, function(lv) {
      construct_ci_from_bootstrap(boot_out = boot_out, level = lv, f = f_one)
    })
    names(ci_by_level) <- level_names

    f_out <- list(
      estimate = f_boot_out$T_hat,
      truth_est = f_truth_out$truth_est,
      u_value = f_u_value,
      ci_by_level = ci_by_level
    )
    if (return_boot) f_out$f_boot <- f_boot_out$r_boot
    f_out
  })

  out <- list(
    h_used = h_used,
    T_hat = boot_out$T_hat,
    eigen_truth = eig_truth_out,
    eigen_ci_by_level = eig_ci,
    eigen_u_value = eig_u_value,
    functional_results = f_results
  )
  if (return_boot) {
    out$r_boot <- boot_out$r_boot
    out$w_bar_boot <- boot_out$w_bar_boot
  }
  if (return_y) out$y <- y
  if (return_K) out$K <- K
  out
}

#' Run Monte Carlo replications in parallel
#'
#' @param setting List specifying one simulation setting (must include `seed`).
#' @param R Number of Monte Carlo replications.
#' @param level_list Vector of confidence levels.
#' @param f_list Optional named list of scalar-valued functionals.
#' @param n_cores Number of parallel worker processes.
#' @param return_y,return_K,return_boot Passed to [run_one_rep()].
#' @param export_names Optional names of extra objects to export to workers.
#' @param outfile Optional log file path for cluster workers.
#'
#' @return A list of length `R` containing replication results.
#' @export
run_mc_parallel <- function(setting,
                            R,
                            level_list,
                            f_list = NULL,
                            n_cores = max(1L, parallel::detectCores() - 1L),
                            return_y = FALSE,
                            return_K = FALSE,
                            return_boot = FALSE,
                            export_names = NULL,
                            outfile = "") {
  seeds <- as.integer(setting$seed) + seq_len(as.integer(R))
  cl <- parallel::makeCluster(as.integer(n_cores), outfile = outfile)
  on.exit(parallel::stopCluster(cl), add = TRUE)
  parallel::clusterEvalQ(cl, library(KPCA))
  if (!is.null(export_names)) {
    parallel::clusterExport(cl = cl, varlist = export_names, envir = parent.frame())
  }

  worker_fun <- function(seed_i) {
    tryCatch(
      run_one_rep(
        setting = setting,
        seed = seed_i,
        level_list = level_list,
        f_list = f_list,
        return_y = return_y,
        return_K = return_K,
        return_boot = return_boot
      ),
      error = function(e) list(error = TRUE, seed = seed_i, message = conditionMessage(e))
    )
  }
  parallel::parLapplyLB(cl = cl, X = seeds, fun = worker_fun)
}
