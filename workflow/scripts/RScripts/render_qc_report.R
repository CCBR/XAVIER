#!/usr/bin/env Rscript
# Render the XAVIER QC report.
#
# Example:
#   Rscript render_qc_report.R \
#     --metrics final_report/data/qc_metrics.csv \
#     --output final_report/qc_report.html \
#     --qmd workflow/scripts/RScripts/qc_report.qmd \
#     --css resources/theme_report.css \
#     --scss resources/theme_no_webfont.scss \
#     --logo resources/xavier_logo.png

script_arg <- grep("^--file=", commandArgs(trailingOnly = FALSE), value = TRUE)
script_dir <- dirname(normalizePath(sub("^--file=", "", script_arg[1])))
source(file.path(script_dir, "report_render_utils.R"))

args <- parse_flag_args(
  commandArgs(trailingOnly = TRUE),
  required = c("metrics", "output", "qmd", "css", "scss", "logo")
)
inputs <- require_files(args[c("metrics", "qmd", "css", "scss", "logo")])

qmd_lines <- inject_report_resource_paths(
  readLines(inputs$qmd, warn = FALSE),
  css_path = inputs$css, scss_path = inputs$scss, logo_path = inputs$logo
)
render_report(qmd_lines, args$output, params = list(qc_metrics = inputs$metrics))
