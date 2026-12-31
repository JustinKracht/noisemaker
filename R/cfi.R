#' Calculate CFI for two correlation matrices
#'
#' Given two correlation matrices of the same dimension, calculate the CFI value
#' using the independence model as the null model. Returns NA if the
#' independence discrepancy is zero.
#'
#' @param Sigma (matrix) Population correlation or covariance matrix (with model
#'   error).
#' @param Omega (matrix) Model-implied population correlation or covariance
#'   matrix.
#'
#' @return The CFI as a single number, or NA if it is undefined.
#' @export
#'
#' @examples
#' Lambda <- kronecker(diag(3), matrix(.6, 5, 1))
#' Phi <- matrix(.3, 3, 3)
#' diag(Phi) <- 1
#' mod <- fa_model(Lambda, Phi)
#' set.seed(42)
#' Omega <- mod$Rpop
#' Sigma <- noisemaker(
#'   mod = mod,
#'   method = "CB",
#'   target_rmsea = 0.05
#' )$Sigma
#' cfi(Sigma, Omega)
cfi <- function(Sigma, Omega) {
  fixed_values(Sigma, Omega, 1)$cfi
}
