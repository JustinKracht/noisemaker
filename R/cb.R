#' Cudeck & Browne (1992) model error method
#'
#' Generate a population correlation matrix using the model described in Cudeck
#' and Browne (1992). This function uses the implementation of the Cudeck and
#' Browne method from Ken Kelley's MBESS package.
#'
#' @param mod A `fungible::simFA()` model object.
#' @param target_rmsea (scalar) Target RMSEA value.
#' @export
#' @references Cudeck, R., & Browne, M. W. (1992). Constructing a covariance
#'   matrix that yields a specified minimizer and a specified minimum
#'   discrepancy function value. *Psychometrika*, *57*(3), 357–369.
#'   <https://doi.org/10/cq6ckd>
#'
#'   Kelley, K. (2017). MBESS (Version 4.0.0 and higher)
#'   \[computer software and manual\]. Accessible from http://cran.r-project.org.

cb <- function(mod,
               target_rmsea) {

  check_number(target_rmsea, "target_rmsea", 0, 1)
  mod <- check_model(mod)
  df <- efa_df(nrow(mod$loadings), ncol(mod$loadings))
  if (target_rmsea == 0) return(mod$Rpop)
  discrep <- target_rmsea^2 * df
  sem_mod <- semify(mod)

  Sigma <- MBESS::Sigma.2.SigmaStar(
    model = sem_mod$model,
    model.par = sem_mod$theta,
    latent.var = sem_mod$latent_var,
    discrep = discrep
  )$Sigma.star

  check_matrix(Sigma, "Sigma", TRUE)
  Sigma
}
