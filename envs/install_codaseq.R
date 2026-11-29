# Install CoDaSeq (Gloor lab; GitHub only) into the active R library.
# Run inside the ranalysis environment:
#   conda run -n ranalysis Rscript envs/install_codaseq.R
# Its dependencies (ALDEx2, car, gridBase, viridis) come from envs/ranalysis.yml,
# so nothing else is installed or upgraded.

# Check that every dependency loads before building CoDaSeq. A package that is
# installed but will not load (for example, a missing compiled library after
# mixing conda channels or running install.packages() inside the environment)
# would otherwise surface as an unclear "lazy loading failed" error.
deps <- c("ALDEx2", "car", "gridBase", "viridis")
broken <- character(0)
for (pkg in deps) {
  ok <- tryCatch({
    suppressPackageStartupMessages(loadNamespace(pkg))
    TRUE
  }, error = function(e) {
    message("Cannot load '", pkg, "': ", conditionMessage(e))
    FALSE
  })
  if (!ok) broken <- c(broken, pkg)
}
if (length(broken) > 0) {
  stop("CoDaSeq dependencies failed to load: ", paste(broken, collapse = ", "),
       ".\nThe ranalysis environment is incomplete. Recreate it with:\n",
       "  conda env remove -n ranalysis\n",
       "  conda env create -f envs/ranalysis.yml\n",
       "then run this script again. See README.md, \"Setup\".", call. = FALSE)
}

if (!requireNamespace("CoDaSeq", quietly = TRUE)) {
  remotes::install_github("ggloor/CoDaSeq/CoDaSeq", upgrade = "never", dependencies = FALSE)
}
stopifnot(requireNamespace("CoDaSeq", quietly = TRUE))
message("CoDaSeq ", packageVersion("CoDaSeq"), " is installed")
