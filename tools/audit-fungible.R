# From the checkout root: Rscript --vanilla tools/audit-fungible.R audit.csv
# Read the source and NAMESPACE as data. Do not load or install the download.
args <- commandArgs(TRUE)
stopifnot(length(args) == 1L)
repo <- "https://cloud.r-project.org"
ap <- available.packages(repos = repo, type = "source", filters = list())
version <- ap["fungible", "Version"]
md5 <- ap["fungible", "MD5sum"]
archive <- download.packages(
  "fungible",
  destdir = tempdir(),
  repos = repo,
  available = ap,
  type = "source"
)[1, 2]
stopifnot(tools::md5sum(archive) == md5)
untar(archive, exdir = tempdir())
pkg <- file.path(tempdir(), "fungible")
exports <- function(file) {
  ns <- parse(file, keep.source = FALSE)
  unlist(lapply(ns, function(expr) {
    if (is.call(expr) && identical(expr[[1]], quote(export))) {
      as.character(expr[-1])
    }
  }))
}
common <- sort(intersect(
  exports("NAMESPACE"),
  exports(file.path(pkg, "NAMESPACE"))
))
compare <- function(name) {
  filename <- paste0("R/", name, ".R")
  original <- system2(
    "git",
    c("show", paste0("68126c5:", filename)),
    stdout = TRUE
  )
  external <- file.path(pkg, filename)
  parsed <- if (file.exists(external)) parse(external, keep.source = FALSE)
  data.frame(
    name,
    version,
    md5,
    same_as_68126c5 = identical(
      parsed,
      parse(text = original, keep.source = FALSE)
    ),
    same_as_checkout = identical(parsed, parse(filename, keep.source = FALSE))
  )
}
result <- do.call(rbind, lapply(common, compare))
print(result)
write.csv(result, args[1], row.names = FALSE)
