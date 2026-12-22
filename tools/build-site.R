# Run from the repository root with the package and site dependencies installed.
pkgdown::build_site(install = FALSE, preview = FALSE)

site <- normalizePath("_site", mustWork = TRUE)
studies <- file.path(site, "studies")
methods <- file.path(site, "methods")
verification <- file.path(site, "verification")
nav <- normalizePath("pkgdown/standalone-nav.html", mustWork = TRUE)
dir.create(studies, showWarnings = FALSE)
dir.create(methods, showWarnings = FALSE)
dir.create(verification, showWarnings = FALSE)

for (report in list.files("studies", pattern = "\\.Rmd$", full.names = TRUE)) {
  message("Rendering ", report)
  rmarkdown::render(
    report,
    output_dir = studies,
    output_options = list(includes = rmarkdown::includes(before_body = nav)),
    params = list(rerun = FALSE),
    envir = new.env(),
    quiet = TRUE
  )
}

guide <- readLines("docs/noisemaker-methods.html", encoding = "UTF-8")
body <- which(guide == "<body>")
stopifnot(length(body) == 1L)
writeLines(append(guide, readLines(nav), after = body), file.path(methods, "index.html"))

stopifnot(file.copy("docs/lean/NoisemakerML.lean", verification, overwrite = TRUE))
render_notes <- function(input, output, title) {
  rmarkdown::pandoc_convert(
    normalizePath(input, mustWork = TRUE),
    to = "html",
    output = file.path(verification, output),
    options = c("--standalone", "--include-before-body", nav,
                "--metadata", paste0("pagetitle=", title))
  )
}
render_notes("docs/lean/README.md", "lean.html", "Noisemaker formula verification")
render_notes("tools/README.md", "release.html", "Noisemaker release checks")
