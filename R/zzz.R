# Suppress notes about no visible binding for data.table
utils::globalVariables(c("X", "Y", "Z", ".data"))

# Set package global option to track whether python setup is completed
.onAttach <- function(libname, pkgname) {
  options(pytlidar.activated = FALSE)
  packageStartupMessage('To enable QSM functions you must run `setup_pytlidar()`')
}

# Oldest supported PyTLidar. run_treeqsm() needs PyTLidar.pipeline (from 1.0.4); 1.1 is required so fits can be seeded. Tested with 1.1.2.
.pytlidar_min_version <- "1.1"

.pytlidar_version <- function() {
  tryCatch(
    as.character(reticulate::import("importlib.metadata")$version("PyTLidar")),
    error = function(e) NA_character_
  )
}

.pytlidar_version_label <- function() {
  v <- .pytlidar_version()
  if (is.na(v)) "not installed" else v
}

.pytlidar_ok <- function() {
  v <- .pytlidar_version()
  !is.na(v) && utils::compareVersion(v, .pytlidar_min_version) >= 0
}

# Seed both random number generators PyTLidar uses: NumPy's and numba's. numba-compiled
# functions (e.g. orthonormal_vectors()) have their own generator, which np.random.seed()
# from Python does not reach, so it is seeded from inside a compiled function.
.seed_pytlidar <- function(seed) {
  seed <- sprintf("%.0f", seed)
  # Runs in Python's __main__ (numba needs the globals to see numpy); names are prefixed _tt_
  reticulate::py_run_string(paste0(
    "import numpy as _tt_np\n",
    "import numba as _tt_numba\n",
    "_tt_np.random.seed(", seed, ")\n",
    "@_tt_numba.njit\n",
    "def _tt_seed(s):\n",
    "    _tt_np.random.seed(s)\n",
    "_tt_seed(", seed, ")\n"
  ))
  invisible(TRUE)
}

.check_pytlidar <- function() {
  # Return immediately if already activated
  if (isTRUE(getOption("pytlidar.activated", FALSE))) {
    return(TRUE)
  }

  message('Activating r-reticulate-pytlidar environment')
  envname <- "r-reticulate-pytlidar"

  if (!reticulate::condaenv_exists(envname)) {
    stop(
      "PyTLidar environment '", envname, "' not found.\n",
      "Run setup_pytlidar() to create it.",
      call. = FALSE
    )
  }

  # Use the environment explicitly
  reticulate::use_condaenv(envname, required = TRUE)

  if (!.pytlidar_ok()) {
    stop(
      "PyTLidar >= ", .pytlidar_min_version, " is required (found: ", .pytlidar_version_label(), ").\n",
      "run_treeqsm() needs PyTLidar.pipeline (1.0.4 or later), and 1.1 or later is required so QSM fits can be seeded.\n",
      "Run setup_pytlidar() to install or upgrade it (restart R first if PyTLidar was already loaded).",
      call. = FALSE
    )
  }

  # Mark as activated for this session
  options(pytlidar.activated = TRUE)

  TRUE
}
