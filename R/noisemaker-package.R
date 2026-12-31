# Compiled code looks up Rcpp's C entry points at run time. They exist only
# after the Rcpp namespace loads, so the import is required.
#' @useDynLib noisemaker, .registration = TRUE
#' @importFrom Rcpp evalCpp
NULL
