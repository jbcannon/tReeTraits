#' Setup PyTLidar Python environment
#'
#' Ensures Python 3.11 is available via conda, creates 'r-reticulate-pytlidar' environment if needed,
#' activates it, and installs required Python modules for PyTLidar.
#'
#' This function **must be called manually** before using any Python-dependent functions.
#' @return `TRUE` if the environment is successfully activated and all required Python modules are available,
#'   `FALSE` if installation of Miniconda was required and R should be restarted.
#' @examples
#' \dontrun{
#' setup_pytlidar()
#' }
#' @export
setup_pytlidar <- function() {
  envname <- "r-reticulate-pytlidar"
  python_version <- "3.11"

  # 1. Ensure conda exists
  conda_exists <- tryCatch({
    reticulate::conda_binary()
    TRUE
  }, error = function(e) {
    FALSE
  })
  if (!conda_exists) {
    message("[INFO] No conda detected. Installing r-miniconda...")
    reticulate::install_miniconda()
    warning("[ACTION REQUIRED] Terminate R and re-run setup_pytlidar()")
    options("pytlidar-activated" = FALSE)
    return(invisible(FALSE))
  }

  # 2. Create environment if missing
  if (!reticulate::condaenv_exists(envname)) {
    message("[INFO] Environment ", envname, " not found. Creating Python ", python_version, " environment...")
    reticulate::conda_create(envname, python_version = python_version)
  }

  # 3. Activate environment
  message("[INFO] Activating environment ", envname, "...")
  reticulate::use_condaenv(envname, required = TRUE)

  # 4. Install or upgrade PyTLidar if it is missing or older than the minimum version
  if (!.pytlidar_ok()) {
    spec <- paste0("PyTLidar>=", .pytlidar_min_version)
    message("[INFO] Installing ", spec, " (found: ", .pytlidar_version_label(), ")")
    reticulate::py_install(spec, envname = envname, method = "auto", pip = TRUE)
    if (!.pytlidar_ok()) {
      warning("[ACTION REQUIRED] PyTLidar >= ", .pytlidar_min_version,
              " is not active in this session (found: ", .pytlidar_version_label(),
              "). Restart R and run setup_pytlidar() again.", call. = FALSE)
      options("pytlidar-activated" = FALSE)
      return(invisible(FALSE))
    }
  } else {
    message("[INFO] PyTLidar ", .pytlidar_version(), " is already installed.")
  }

  # 5. Success
  message("[SUCCESS] PyTLidar environment ready! You can now use Python functions.")
  options("pytlidar-activated" = TRUE)
  invisible(TRUE)
}
