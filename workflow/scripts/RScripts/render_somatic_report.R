#!/usr/bin/env Rscript
# Render the XAVIER somatic variant report.
#
# Example:
#   Rscript render_somatic_report.R \
#     --maf somatic_paired/SNP_Indels/merged_somatic_variants/cohort_summary/all_somatic_variants.maf \
#     --callers mutect2,strelka,vardict \
#     --genome hg38 \
#     --output final_report/somatic_report.html \
#     --qmd workflow/scripts/RScripts/somatic_report.qmd \
#     --helpers workflow/scripts/RScripts/report_oncoplot_helpers.R \
#     --css resources/theme_report.css \
#     --scss resources/theme_no_webfont.scss \
#     --logo resources/xavier_logo.png

script_arg <- grep("^--file=", commandArgs(trailingOnly = FALSE), value = TRUE)
script_dir <- dirname(normalizePath(sub("^--file=", "", script_arg[1])))
source(file.path(script_dir, "report_render_utils.R"))

args <- parse_flag_args(
  commandArgs(trailingOnly = TRUE),
  required = c("maf", "callers", "genome", "output", "qmd", "helpers", "css", "scss", "logo")
)
inputs <- require_files(args[c("maf", "qmd", "helpers", "css", "scss", "logo")])

qmd_lines <- inject_report_resource_paths(
  readLines(inputs$qmd, warn = FALSE),
  css_path = inputs$css, scss_path = inputs$scss, logo_path = inputs$logo
)
render_report(qmd_lines, args$output, params = list(
  maf = inputs$maf,
  callers = args$callers,
  genome = args$genome,
  helpers = inputs$helpers
))
