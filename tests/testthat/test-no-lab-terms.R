# Guard: no lab-specific strings in the package.
# The term list is private (it would itself disclose the terms), so it lives
# outside the repository: <workspace>/private/forbidden_terms.txt, one term per
# line, or the file named by the CGX_FORBIDDEN_TERMS environment variable.
# Without the list (public CI, CRAN) the test is skipped.

pkg_root <- normalizePath(testthat::test_path("..", ".."), mustWork = FALSE)
terms_file <- Sys.getenv("CGX_FORBIDDEN_TERMS",
                         file.path(dirname(pkg_root), "private", "forbidden_terms.txt"))

test_that("package sources contain no lab-specific terms", {
  skip_if_not(file.exists(terms_file), "private term list not available")
  skip_if_not(dir.exists(file.path(pkg_root, "R")), "package sources not available")
  terms <- unique(trimws(readLines(terms_file, warn = FALSE)))
  terms <- terms[nzchar(terms)]
  esc <- function(t) gsub("([][{}()+*^$|\\\\?.])", "\\\\\\1", t)
  rx <- vapply(terms, function(t) {
    pre <- if (grepl("^[A-Za-z0-9]", t)) "(?<![A-Za-z0-9])" else ""
    post <- if (grepl("[A-Za-z0-9]$", t)) "(?![A-Za-z0-9])" else ""
    paste0(pre, esc(t), post)
  }, character(1))
  files <- list.files(pkg_root, recursive = TRUE, all.files = TRUE, full.names = TRUE)
  # docs/ is the published site, so it is checked too, apart from the
  # third-party libraries in docs/deps. R CMD check's directory and the
  # editor's own files are never committed. layout.xlsx holds the same names
  # as layout.txt.
  files <- files[!grepl("/[.]git/|/docs/deps/|/[.]Rproj[.]user/|/[.]Rhistory$|[.]Rcheck/|[.](rds|png|pdf|gz|zip|tgz|xlsx)$", files)]
  hits <- character()
  for (f in files) {
    txt <- paste(readLines(f, warn = FALSE), collapse = "\n")
    for (i in seq_along(rx)) {
      if (grepl(rx[i], txt, perl = TRUE)) hits <- c(hits, paste0(sub(paste0(pkg_root, "/"), "", f, fixed = TRUE), ": ", terms[i]))
    }
  }
  expect(length(hits) == 0, paste(c("Lab-specific terms found:", hits), collapse = "\n"))
})
