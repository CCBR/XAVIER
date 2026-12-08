# Shared helpers for the XAVIER report render wrappers.

#' Parse "--flag value" command-line arguments.
#'
#' @param args Character vector from commandArgs(trailingOnly = TRUE).
#' @param required Flag names, without "--", that must be present.
#' @param optional Flag names, without "--", that may be present.
#' @return Named list of values; "-" in a flag name becomes "_".
parse_flag_args <- function(args, required, optional = character(0)) {
  allowed <- c(required, optional)
  parsed <- list()
  i <- 1L
  while (i <= length(args)) {
    flag <- sub("^--", "", args[[i]])
    if (!startsWith(args[[i]], "--") || !flag %in% allowed) {
      stop("Unknown argument: ", args[[i]])
    }
    if (i == length(args)) stop("Missing value for argument: ", args[[i]])
    parsed[[gsub("-", "_", flag)]] <- args[[i + 1L]]
    i <- i + 2L
  }
  absent <- setdiff(gsub("-", "_", required), names(parsed))
  if (length(absent)) {
    stop(
      "Missing required arguments: ",
      paste0("--", gsub("_", "-", absent), collapse = ", ")
    )
  }
  parsed
}

#' Check that every input file exists and return absolute paths.
#'
#' @param paths Named list of file paths, named by the flag they came from.
#' @return The same named list with normalized absolute paths.
require_files <- function(paths) {
  for (name in names(paths)) {
    if (!file.exists(paths[[name]])) {
      stop("Input file for --", gsub("_", "-", name), " not found: ", paths[[name]])
    }
  }
  lapply(paths, normalizePath, mustWork = TRUE)
}

#' Escape a string for use inside an HTML attribute.
#'
#' @param value Character scalar.
#' @return Escaped character scalar.
escape_html_attr <- function(value) {
  value <- gsub("&", "&amp;", value, fixed = TRUE)
  value <- gsub("\"", "&quot;", value, fixed = TRUE)
  value <- gsub("<", "&lt;", value, fixed = TRUE)
  gsub(">", "&gt;", value, fixed = TRUE)
}

#' Point a report qmd at the CSS, SCSS theme and logo to embed.
#'
#' @param qmd_lines Lines of the qmd template.
#' @param css_path,scss_path,logo_path Absolute paths to the resources.
#' @return Edited qmd lines.
inject_report_resource_paths <- function(qmd_lines, css_path, scss_path, logo_path) {
  css_idx <- grep("^\\s*css:\\s*", qmd_lines)
  scss_idx <- grep("theme_no_webfont\\.scss", qmd_lines)
  if (!length(css_idx)) stop("Cannot find the 'css:' key in the report qmd")
  if (!length(scss_idx)) stop("Cannot find the theme_no_webfont.scss entry in the report qmd")
  if (!any(grepl("__XAVIER_LOGO_PATH__", qmd_lines, fixed = TRUE))) {
    stop("Cannot find __XAVIER_LOGO_PATH__ in the report qmd")
  }
  qmd_lines[css_idx[1]] <- paste0("    css: \"", css_path, "\"")
  prefix <- sub("(^\\s*-\\s*).*$", "\\1", qmd_lines[scss_idx[1]])
  qmd_lines[scss_idx[1]] <- paste0(prefix, "\"", scss_path, "\"")
  gsub("__XAVIER_LOGO_PATH__", escape_html_attr(logo_path), qmd_lines, fixed = TRUE)
}

#' Render qmd lines to a self-contained HTML file.
#'
#' Rendering happens in a temporary directory, so a failed render leaves
#' nothing behind in the output directory.
#'
#' @param qmd_lines Lines of the qmd to render.
#' @param out_html Path of the HTML file to write.
#' @param params Named list of Quarto execute parameters.
#' @return `out_html`, invisibly.
render_report <- function(qmd_lines, out_html, params) {
  if (Sys.which("quarto") == "") stop("quarto executable not found in PATH")
  out_dir <- dirname(out_html)
  dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
  out_html <- file.path(normalizePath(out_dir, mustWork = TRUE), basename(out_html))

  work_dir <- tempfile("xavier_report_")
  dir.create(work_dir, recursive = TRUE)
  on.exit(unlink(work_dir, recursive = TRUE), add = TRUE)
  writeLines(qmd_lines, file.path(work_dir, "report.qmd"))
  jsonlite::write_json(params, file.path(work_dir, "params.json"),
    auto_unbox = TRUE, null = "null"
  )

  old_wd <- setwd(work_dir)
  on.exit(setwd(old_wd), add = TRUE, after = FALSE)
  status <- system2("quarto", c(
    "render", "report.qmd", "--to", "html",
    "--output", "report.html", "--execute-params", "params.json"
  ))
  if (!identical(status, 0L)) stop("Quarto render failed with exit status ", status)
  if (!file.copy(file.path(work_dir, "report.html"), out_html, overwrite = TRUE)) {
    stop("Could not write report to: ", out_html)
  }
  cat("Report written to:", out_html, "\n")
  invisible(out_html)
}
