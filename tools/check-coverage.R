# Run from the package root. No upload is performed by this script.
coverage <- covr::package_coverage(type = "tests", allow_failures = FALSE)
print(coverage)
if (!isTRUE(covr::percent_coverage(coverage) == 100)) {
  print(covr::zero_coverage(coverage))
  stop("Package tests must cover every executable R and C++ line.")
}
