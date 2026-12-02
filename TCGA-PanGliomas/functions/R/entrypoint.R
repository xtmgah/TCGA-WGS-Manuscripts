# Shared entry point for scripts and executable R Markdown reports.
run_reproduction <- function(repo, args = character()) {
  runtime_path <- file.path(repo, ".local/runtime.json")
  runtime <- if (file.exists(runtime_path)) jsonlite::fromJSON(runtime_path) else list()
  default_python <- if (is.null(runtime$python)) "python3" else runtime$python
  default_r <- if (is.null(runtime$rscript)) file.path(R.home("bin"), "Rscript") else runtime$rscript
  python <- Sys.getenv("PANGLIOMA_PYTHON", unset = default_python)
  rscript <- Sys.getenv("PANGLIOMA_RSCRIPT", unset = default_r)

  # Keep support for older local installs with dependencies next to the scripts.
  deps <- file.path(repo, ".local/python_deps")
  if (!nzchar(Sys.getenv("PANGLIOMA_PYTHON")) && dir.exists(deps)) {
    old_path <- Sys.getenv("PYTHONPATH", unset = NA_character_)
    on.exit(if (is.na(old_path)) Sys.unsetenv("PYTHONPATH") else Sys.setenv(PYTHONPATH = old_path))
    paths <- if (is.na(old_path) || !nzchar(old_path)) deps else c(deps, old_path)
    Sys.setenv(PYTHONPATH = paste(paths, collapse = .Platform$path.sep))
  }
  cmd <- c(file.path(repo, "functions/python/run.py"), args, "--rscript", rscript)
  result <- system2(python, args = vapply(cmd, shQuote, character(1)),
                    env = "PYTHONDONTWRITEBYTECODE=1")
  if (result != 0) stop("Reproduction failed. See the error above.", call. = FALSE)
  invisible(result)
}
