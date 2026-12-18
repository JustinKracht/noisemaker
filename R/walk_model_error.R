#' Process population correlation draws in bounded chunks
#'
#' @inheritParams add_model_error
#' @param callback Function receiving one `noisy_cor` chunk at a time.
#'   The return value is discarded. Save or summarize the chunk inside
#'   the callback. Callback errors always propagate to the caller.
#' @param chunk_size Maximum number of matrices per callback.
#' @details Chunks share one WB calibration. The `.draw` column in
#'   [fit_indices()] uses absolute indices while `chunk[[i]]` uses the local
#'   position. With identical seeds, results match [add_model_error()] if
#'   the callback does not consume random numbers. Memory for the matrix
#'   array is about 8 times p squared times chunk_size bytes, where p is the
#'   number of items. Retaining chunks in the callback increases memory use.
#' @return Invisibly, the resolved method, including any generated calibration.
#' @examples
#' set.seed(42)
#' walk_model_error(matrix(.6, 6, 1), method_cb(), rmsea = .05, n = 5,
#'                  chunk_size = 2, callback = function(x) print(fit_indices(x)))
#' @export
walk_model_error <- function(mod, method, rmsea = NULL, cfi = NULL, n = 1L,
                             fit = "fixed", on_error = "stop",
                             callback, chunk_size = 100L) {
  if (!is.function(callback)) stop("callback must be a function.")
  check_number(chunk_size, "chunk_size", 1, integer = TRUE)
  spec <- prepare_generation(mod, method, rmsea, cfi, n, fit, on_error)
  call <- match.call()
  first <- 1
  while (first <= n) {
    last <- min(n, first + chunk_size - 1)
    chunk <- generate_chunk(spec, seq.int(first, last), call)
    callback(chunk)
    rm(chunk)
    first <- last + 1
  }
  invisible(spec$method)
}
