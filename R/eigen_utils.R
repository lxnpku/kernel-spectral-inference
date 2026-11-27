# Compute the top r_max eigenvalues of a symmetric matrix in descending order.
get_top_eigenvalues <- function(K, r_max) {
  K <- (K + t(K)) / 2
  n <- nrow(K)
  if (r_max < n && n > 3 && requireNamespace("RSpectra", quietly = TRUE)) {
    vals <- RSpectra::eigs_sym(K, k = r_max, which = "LA", opts = list(retvec = FALSE))$values
    return(sort(vals, decreasing = TRUE))
  }
  if (r_max < n && n > 3) {
    warning("Package 'RSpectra' is not installed; falling back to full eigen decomposition.",
            call. = FALSE)
  }
  vals <- eigen(K, symmetric = TRUE, only.values = TRUE)$values
  sort(vals, decreasing = TRUE)[seq_len(r_max)]
}
