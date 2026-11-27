# Remove failed worker replications returned by run_mc_parallel().
drop_failed_reps <- function(out) {
  failed <- vapply(out, function(x) is.list(x) && isTRUE(x$error), logical(1))
  if (any(failed)) warning(sum(failed), " failed replication(s) removed.", call. = FALSE)
  out <- out[!failed]
  if (!length(out)) stop("No successful replications remain.", call. = FALSE)
  out
}

# Compute empirical coverage indicators and rates for leading eigenvalues.
compute_eigen_coverage <- function(out) {
  first <- out[[1]]
  rep_num <- length(out)
  eig_names <- names(first$eigen_truth$truth_est)
  if (is.null(eig_names)) eig_names <- paste0("eig_", seq_along(first$eigen_truth$truth_est))
  level_names <- names(first$eigen_ci_by_level)
  if (is.null(level_names)) level_names <- paste0("level_", seq_along(first$eigen_ci_by_level))

  cover_array <- array(
    NA_real_,
    dim = c(rep_num, length(level_names), length(eig_names)),
    dimnames = list(paste0("rep_", seq_len(rep_num)), level_names, eig_names)
  )
  for (i in seq_along(out)) {
    truth <- out[[i]]$eigen_truth$truth_est
    for (a in seq_along(level_names)) {
      ci <- out[[i]]$eigen_ci_by_level[[a]]$ci
      cover_array[i, a, ] <- as.numeric(ci[, "lower"] <= truth & truth <= ci[, "upper"])
    }
  }
  list(coverage_rate = apply(cover_array, c(2, 3), mean), coverage_indicator = cover_array)
}

# Summarize estimates, U values, truth, and coverage for smooth functionals.
summarize_functional_results <- function(out) {
  first <- out[[1]]
  f_num <- length(first$functional_results)
  if (f_num == 0L) {
    return(list(
      estimate_matrix = NULL, u_value_matrix = NULL,
      coverage_rate = NULL, coverage_indicator = NULL,
      truth_matrix = NULL, truth_mean = NULL
    ))
  }

  rep_num <- length(out)
  rep_names <- paste0("rep_", seq_len(rep_num))
  f_names <- names(first$functional_results)
  if (is.null(f_names)) f_names <- paste0("f_", seq_len(f_num))
  f_names[f_names == ""] <- paste0("f_", which(f_names == ""))
  level_names <- names(first$functional_results[[1]]$ci_by_level)
  if (is.null(level_names)) {
    level_names <- paste0("level_", seq_along(first$functional_results[[1]]$ci_by_level))
  }

  mat_dim <- list(rep_names, f_names)
  estimate_mat <- matrix(NA_real_, rep_num, f_num, dimnames = mat_dim)
  u_value_mat  <- matrix(NA_real_, rep_num, f_num, dimnames = mat_dim)
  truth_mat    <- matrix(NA_real_, rep_num, f_num, dimnames = mat_dim)
  cover_array  <- array(NA_real_, c(rep_num, length(level_names), f_num),
                        dimnames = list(rep_names, level_names, f_names))

  for (i in seq_along(out)) {
    for (j in seq_len(f_num)) {
      one <- out[[i]]$functional_results[[j]]
      estimate_mat[i, j] <- one$estimate
      u_value_mat[i, j]  <- one$u_value
      truth_mat[i, j]    <- one$truth_est
      for (a in seq_along(level_names)) {
        ci <- as.numeric(one$ci_by_level[[a]]$ci)
        cover_array[i, a, j] <- as.numeric(ci[1] <= one$truth_est && one$truth_est <= ci[2])
      }
    }
  }

  list(
    estimate_matrix = estimate_mat,
    u_value_matrix = u_value_mat,
    coverage_rate = apply(cover_array, c(2, 3), mean),
    coverage_indicator = cover_array,
    truth_matrix = truth_mat,
    truth_mean = colMeans(truth_mat)
  )
}

#' Summarize Monte Carlo simulation results
#'
#' @param mc_out Output from [run_mc_parallel()] or a list of [run_one_rep()] outputs.
#'
#' @return A list of estimate matrices, U-value matrices, empirical coverage
#'   rates/indicators, and population truth matrices/averages.
#' @export
summarize_mc_results <- function(mc_out) {
  out <- drop_failed_reps(mc_out)
  first <- out[[1]]
  eig_names <- names(first$T_hat)
  if (is.null(eig_names)) eig_names <- paste0("eig_", seq_along(first$T_hat))

  rep_num <- length(out)
  eig_num <- length(eig_names)
  mat_dim <- list(paste0("rep_", seq_len(rep_num)), eig_names)

  eig_estimate_matrix <- matrix(NA_real_, rep_num, eig_num, dimnames = mat_dim)
  eig_u_value_matrix  <- matrix(NA_real_, rep_num, eig_num, dimnames = mat_dim)
  eig_truth_matrix    <- matrix(NA_real_, rep_num, eig_num, dimnames = mat_dim)

  for (i in seq_along(out)) {
    eig_estimate_matrix[i, ] <- as.numeric(out[[i]]$T_hat)
    eig_u_value_matrix[i, ]  <- as.numeric(out[[i]]$eigen_u_value)
    eig_truth_matrix[i, ]    <- as.numeric(out[[i]]$eigen_truth$truth_est)
  }

  eig_coverage <- compute_eigen_coverage(out)
  fun_summary <- summarize_functional_results(out)

  list(
    eig_estimate_matrix = eig_estimate_matrix,
    eig_u_value_matrix = eig_u_value_matrix,
    eig_coverage_rate = eig_coverage$coverage_rate,
    eig_coverage_indicator = eig_coverage$coverage_indicator,
    eig_truth_matrix = eig_truth_matrix,
    eig_truth_mean = colMeans(eig_truth_matrix),
    fun_estimate_matrix = fun_summary$estimate_matrix,
    fun_u_value_matrix = fun_summary$u_value_matrix,
    fun_coverage_rate = fun_summary$coverage_rate,
    fun_coverage_indicator = fun_summary$coverage_indicator,
    fun_truth_matrix = fun_summary$truth_matrix,
    fun_truth_mean = fun_summary$truth_mean
  )
}
