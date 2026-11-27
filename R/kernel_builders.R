# Precompute pairwise Euclidean distances for kernel construction.
compute_pairwise_info <- function(x) {
  dist_mat <- as.matrix(stats::dist(x))
  list(
    D = dist_mat,
    D2 = dist_mat^2,
    upper = dist_mat[upper.tri(dist_mat)]
  )
}

# Gaussian kernel: kappa(u) = exp(-u^2 / 2).
K_fun_gaussian <- function(pairwise_info, h, x) {
  exp(-pairwise_info$D2 / (2 * h^2))
}

#' Create a kernel matrix builder
#'
#' @param kernel `"gaussian"` or a custom function `(pairwise_info, h, x) -> K`.
#' @param h Fixed bandwidth; if `NULL`, selected as the `alpha`-quantile of
#'   pairwise Euclidean distances.
#' @param alpha Quantile level in `(0, 1)` used when `h` is `NULL`.
#'
#' @return A function mapping a data matrix `x` to a symmetric kernel matrix
#'   with attribute `"h"`.
#' @export
make_K_builder <- function(kernel = "gaussian", h = NULL, alpha = NULL) {
  kernel_fun <- if (is.function(kernel)) {
    kernel
  } else if (identical(kernel, "gaussian")) {
    K_fun_gaussian
  } else {
    stop("Unknown kernel type: ", kernel, call. = FALSE)
  }

  function(x) {
    x <- as.matrix(x)
    pairwise <- compute_pairwise_info(x)
    h_val <- if (is.null(h)) {
      as.numeric(stats::quantile(pairwise$upper, probs = alpha, names = FALSE))
    } else {
      h
    }
    K <- kernel_fun(pairwise, h_val, x)
    K <- (K + t(K)) / 2
    attr(K, "h") <- h_val
    K
  }
}
