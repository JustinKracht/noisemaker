# Run from the repository root with the package and site dependencies installed.
pkgdown::build_site(install = FALSE, preview = FALSE)

site <- normalizePath("_site", mustWork = TRUE)
studies <- file.path(site, "studies")
verification <- file.path(site, "verification")
nav <- normalizePath("pkgdown/standalone-nav.html", mustWork = TRUE)
dir.create(studies, showWarnings = FALSE)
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

stopifnot(file.copy(
  "docs/lean/NoisemakerML.lean",
  verification,
  overwrite = TRUE
))
rmarkdown::pandoc_convert(
  normalizePath("tools/README.md", mustWork = TRUE),
  to = "html",
  output = file.path(verification, "release.html"),
  options = c(
    "--standalone",
    "--include-before-body",
    nav,
    "--metadata",
    "pagetitle=Noisemaker release checks"
  )
)
