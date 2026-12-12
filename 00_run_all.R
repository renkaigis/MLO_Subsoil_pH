# Lower Hunter Valley subsoil pH. Figures 3 and 5–12, Tables 1–5.

# 1. Set the working directory to the folder containing this script.
editor <- tryCatch(rstudioapi::getSourceEditorContext()$path, error = function(e) NULL)
src <- unlist(lapply(rev(sys.frames()), `[[`, "ofile"))
cli <- sub("^--file=", "", grep("^--file=", commandArgs(), value = TRUE))
paths <- c(src, editor, gsub("~+~", " ", cli, fixed = TRUE), "00_run_all.R")
setwd(dirname(paths[file.exists(paths)][1]))

# 2. Calculate MOSI and compare the models (Tables 1, 2, 4 and 5).
run <- function(script, args = character()) {
  status <- system2(file.path(R.home("bin"), "Rscript"), c("--vanilla", script, args))
  stopifnot(status == 0)
}
refit <- "--refit" %in% commandArgs(TRUE)
run("01_precompute_mosi.R")
run("02_main_analysis.R", "--refit"[refit])
run("02_sensitivity_analysis.R", "permutation"[refit])

# 3. Draw Figures 3, 5 and 7–12.
run("03_main_plot.R")

# 4. Summarise survey coverage and paired errors (Figure 6 and Table 3).
run("04_map_diagnostics.R")
