#' Construct mass-corrected bootstrap confidence intervals
#'
#' Implements Eq. (4) of the paper. Because `r_boot` has the opposite sign to
#' `r_b` in Eq. (3), the lower/upper endpoints subtract the upper/lower
#' empirical quantiles of `r_boot`.
#'
#' @param boot_out Output from [bootstrap_eigen_serial()].
#' @param level Confidence level in `(0, 1)`. Default is `0.95`.
#' @param f Optional scalar-valued functional of the leading eigenvalues.
#'
#' @return A list with `mode`, `level`, `estimate`, and `ci` (plus `r_boot`
#'   when `f` is supplied).
#' @export
construct_ci_from_bootstrap <- function(boot_out, level = 0.95, f = NULL) {
  probs <- c((1 - level) / 2, (1 + level) / 2)

  if (is.null(f)) {
    T_hat <- boot_out$T_hat
    sigma_w <- boot_out$sigma_w
    q <- apply(boot_out$r_boot, 2, stats::quantile, probs = probs, na.rm = TRUE, names = FALSE)
    ci <- cbind(lower = T_hat - q[2, ] / sigma_w, upper = T_hat - q[1, ] / sigma_w)
    rownames(ci) <- paste0("eig_", seq_along(T_hat))
    return(list(mode = "eigenvalues", level = level, estimate = T_hat, ci = ci))
  }

  # bootstrap_apply_f() already divides functional fluctuations by sigma_w.
  boot_f <- bootstrap_apply_f(boot_out, f)
  q <- stats::quantile(boot_f$r_boot, probs = probs, na.rm = TRUE, names = FALSE)
  ci <- c(lower = boot_f$T_hat - q[2], upper = boot_f$T_hat - q[1])
  list(
    mode = "functional",
    level = level,
    estimate = boot_f$T_hat,
    ci = ci,
    r_boot = boot_f$r_boot
  )
}
