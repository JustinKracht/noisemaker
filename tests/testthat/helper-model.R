fixture <- function(p = 9L, k = 3L, loading = .6, rho = .3) {
  L <- diag(k)[rep(seq_len(k), length.out = p), , drop = FALSE] * loading
  P <- matrix(rho, k, k)
  diag(P) <- 1
  O <- tcrossprod(L %*% P, L)
  diag(O) <- 1
  list(loadings = L, Phi = P, Rpop = O)
}
