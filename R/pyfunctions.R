
#' Run TreeQSM on a LAS/LAZ file using PyTLidar
#'
#' Processes a point cloud, filters and normalizes it, then runs the PyTLidar TreeQSM model
#' to reconstruct cylinders representing the tree structure.
#'
#' @param file Path to the input LAS or LAZ file.
#' @param output_dir Directory to save output files; temporary if NULL.
#' @param intensity_threshold Minimum point intensity to retain.
#' @param resolution Thinning voxel size (m).
#' @param patch_diam1 Numeric vector of patch diameter 1 parameters.
#' @param patch_diam2min Numeric vector of minimum patch diameter 2.
#' @param patch_diam2max Numeric vector of maximum patch diameter 2.
#' @param optimizing_metrics Character vector of  metric names to average and
#' minimize when selecting the best QSM fit. See Details
#' @param verbose Logical; whether to print details during processing.
#' @param seed Integer random seed (0 to 2^32 - 1) applied before the fit so that the
#'   same point cloud and settings give the same QSM. Defaults to `1`. Use `NULL` for
#'   an unseeded (random) fit. See Details.
#' @return A list with elements:
#'   \itemize{
#'     \item \code{qsm_pars}: Data frame of selected patch parameters and fit metrics,
#'       plus the `pytlidar_version` and `seed` used.
#'     \item \code{qsm}: Data frame of cylinder-level QSM output.
#'   }
#' @details
#' The \code{optimizing_metrics} argument controls which point-to-cylinder distance
#' summaries are used to evaluate TreeQSM fits. These metrics quantify how closely
#' reconstructed cylinders match the underlying point cloud and are computed for
#' different structural components of the tree.
#'
#' Available metrics include:
#' \itemize{
#'   \item \code{median}, \code{mean}, \code{max}, \code{std}: Overall point–to–cylinder distances.
#'   \item \code{TrunkMedian}, \code{TrunkMean}, \code{TrunkMax}, \code{TrunkStd}: Trunk-only distances.
#'   \item \code{BranchMedian}, \code{BranchMean}, \code{BranchMax}, \code{BranchStd}: All branch distances.
#'   \item \code{Branch1Median}, \code{Branch1Mean}, \code{Branch1Max}, \code{Branch1Std}: First-order branch distances.
#'   \item \code{Branch2Median}, \code{Branch2Mean}, \code{Branch2Max}, \code{Branch2Std}: Second-order branch distances.
#' }
#'
#' When multiple metrics are supplied, their row-wise mean is computed and minimized
#' to select the best-fitting QSM, allowing users to balance fit quality across
#' different tree components.
#'
#' TreeQSM uses random numbers when covering the point cloud with patches, so
#' repeated unseeded fits of the same tree differ (cylinder counts and volume can
#' change by 10% or more). With a `seed`, both random number generators PyTLidar
#' uses (NumPy's and numba's) are seeded before the fit, so repeating the call with
#' the same file, parameters, `seed` and PyTLidar version returns the same QSM.
#' Results are not expected to match across PyTLidar versions or seeds, so the
#' version and seed are returned in `qsm_pars`.
#' @return A list with elements:
#'   \describe{
#'     \item{qsm_pars}{Data frame of patch parameters and fit metrics.}
#'     \item{qsm}{Data frame of cylinder-level QSM output.}
#'   }
#' @export
#' @importFrom lidR readLAS filter_poi las_update
#' @importFrom reticulate import
#' @importFrom dplyr mutate rowwise arrange select
#' @examples
#' \dontrun{
#' file <- system.file("extdata", "tree_0744.laz", package="tReeTraits")
#' run_treeqsm(file)
#' }
run_treeqsm <- function(
    file,
    output_dir = NULL,
    intensity_threshold = 40000,
    resolution = 0.02,
    patch_diam1 = c(0.05, 0.10),
    patch_diam2min = c(0.04, 0.05),
    patch_diam2max = c(0.12, 0.14),
    optimizing_metrics = c('TrunkMean', 'Branch1Mean'),
    verbose = TRUE,
    seed = 1L
) {
  stopifnot(
    length(patch_diam1) > 0,
    length(patch_diam2min) > 0,
    length(patch_diam2max) > 0
  )
  if (!is.null(seed) && !(is.numeric(seed) && length(seed) == 1 && is.finite(seed) &&
                          seed >= 0 && seed < 2^32 && seed == round(seed))) {
    stop("seed must be NULL or a single whole number between 0 and 2^32 - 1.")
  }
  if (length(optimizing_metrics) == 0) {
    stop("optimizing_metrics must contain at least one valid metric name.")
  }
  optimizing_metric_choices = c("median", "mean", "max", "std", "TrunkMedian",
                                "TrunkMean", "TrunkMax", "TrunkStd", "BranchMedian",
                                "BranchMean", "BranchMax", "BranchStd", "Branch1Median",
                                "Branch1Mean", "Branch1Max", "Branch1Std", "Branch2Median",
                                "Branch2Mean", "Branch2Max", "Branch2Std")
  optimizing_metrics = match.arg(optimizing_metrics,
                                 choices = optimizing_metric_choices,
                                 several.ok=TRUE)

  # check and setup pytlidar environemnt as needed.
  .check_pytlidar()

  message("Preparing output directory...")
  if (is.null(output_dir)) {
    output_dir <- file.path(tempdir(check = TRUE), paste0("QSM_tmp_", Sys.getpid()))
    dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)
    on.exit({
      try(unlink(output_dir, recursive = TRUE, force = TRUE))
    }, add = TRUE)
  } else if (!dir.exists(output_dir)) {
    dir.create(output_dir, recursive = TRUE)
  }
  output_dir <- normalizePath(output_dir, winslash = "/", mustWork = TRUE)

  # Thin, intensity-filter, normalize, and recenter point cloud
  message("Reading and preprocessing LAS file...")
  las <- readLAS(file, filter = paste0("-thin_with_voxel ", resolution))
  las <- filter_poi(las, .data$Intensity > intensity_threshold)
  las <- normalize_las(las)
  las <- recenter_las(las, height = 1)
  las <- lidR::las_update(las)

  # Point matrix handed to Python; reticulate converts it to a numpy array
  P <- as.matrix(las@data[, c("X", "Y", "Z")])

  # build_inputs sets the patch diameters, ball radii and flags the way the PyTLidar CLIs do.
  # convert = FALSE keeps the dict in Python so single values survive the trip to treeqsm.
  pipeline <- import("PyTLidar.pipeline", convert = FALSE, delay_load = TRUE)
  inputs <- pipeline$build_inputs(
    P,
    custom = list(as.list(patch_diam1), as.list(patch_diam2min), as.list(patch_diam2max)),
    savemat = 0L,
    savetxt = 1L,
    plot = 0L,
    disp = if (verbose) 2L else 1L,
    savepdf = 0L
  )
  inputs <- reticulate::py_get_item(inputs, 0L)

  if (!is.null(seed)) .seed_pytlidar(seed)

  message("Running PyTLidar TreeQSM...")
  res <- tryCatch(
    reticulate::py_to_r(pipeline$run_qsm(P, inputs, results_dir = output_dir)),
    error = function(e) stop("Error running PyTLidar TreeQSM: ", e$message)
  )

  results = res[[1]]
  # Ensure results is always a list of fits
  if (!all(sapply(results, function(x) "pmdistance" %in% names(x)))) {
    results <- list(results)
  }
  metrics = setdiff(names(results[[1]]$pmdistance), "CylDist")
  fits <- as.data.frame(
    do.call(
      rbind.data.frame,
      lapply(results, function(x) {
        c(
          list(
            PatchDiam1    = x$PatchDiam1,
            PatchDiam2Max = x$PatchDiam2Max,
            PatchDiam2Min = x$PatchDiam2Min,
            file          = x$file_id
          ),
          as.list(
            vapply(metrics, function(m) x$pmdistance[[m]], numeric(1))
          )
        )
      })
    )
  )
  fits$distance <- rowMeans(fits[, optimizing_metrics, drop = FALSE], na.rm = TRUE)
  fits = dplyr::arrange(fits, .data$distance)
  parameters = dplyr::select(dplyr::slice(fits, 1),
                             dplyr::starts_with("PatchDiam"), .data$distance, dplyr::all_of(optimizing_metrics))
  best_qsm = file.path(output_dir, 'results', paste0('cylinder_', fits$file[1], '.txt'))
  qsm <- .read_qsm_raw(normalizePath(best_qsm))
  parameters$pytlidar_version <- .pytlidar_version()
  parameters$seed <- if (is.null(seed)) NA_real_ else as.numeric(seed)
  list(qsm_pars = parameters, qsm = qsm)
}


#' Read a PyTLidar QSM file
#'
#' Reads a PyTLidar-generated cylinder file and converts it into a tidy data frame
#' with start/end coordinates, radius, length, volume, and branching order.
#'
#' @param cyl_file Path to the PyTLidar cylinder output file (.txt).
#' @return A data frame with columns startX, startY, startZ, endX, endY, endZ,
#'   cyl_ID, parent_ID, extension_ID, radius_cyl, length, volume, branching_order.
#'
#' @details
#' PyTLidar writes `parent` and `extension` as 0-based row indices (`-1` and `0`
#' mean "none"). Here `cyl_ID` is the 1-based row number, so `parent_ID` and
#' `extension_ID` are shifted by one to point at `cyl_ID`: `parent_ID = 0` means
#' no parent and `extension_ID = 0` means no extension.
#' @importFrom stringr str_split
#' @importFrom readr read_delim
#' @importFrom dplyr mutate select row_number
.read_qsm_raw <- function(cyl_file) {
  headers <- stringr::str_split(readLines(cyl_file, n = 1), "\t")[[1]]
  cyl <- readr::read_delim(cyl_file, skip = 1, col_names = FALSE, delim = "\t", show_col_types = FALSE)

  new_headers <- c(
    headers[1:2],                       # radius, length
    paste0("start", c("X","Y","Z")),    # start coordinates
    paste0("dir", c("X","Y","Z")),      # direction vector
    headers[5:length(headers)]
  )
  colnames(cyl) <- new_headers

  cyl <- dplyr::mutate(cyl,
                       endX = .data$startX + .data$dirX * .data$`length (m)`,
                       endY = .data$startY + .data$dirY * .data$`length (m)`,
                       endZ = .data$startZ + .data$dirZ * .data$`length (m)`,
                       cyl_ID = dplyr::row_number(),
                       parent_ID = .data$parent + 1L,   # PyTLidar is 0-based; cyl_ID is 1-based
                       extension_ID = dplyr::if_else(.data$extension > 0, .data$extension + 1L, 0L),  # 0 = none
                       length = .data$`length (m)`,
                       radius_cyl = .data$`radius (m)`,
                       volume = pi * .data$radius_cyl^2 * .data$`length (m)`,
                       branching_order = .data$branch_order)

  cyl <- dplyr::select(cyl, dplyr::all_of(c(
    "startX", "startY", "startZ",
    "endX", "endY", "endZ",
    "cyl_ID", "parent_ID", "extension_ID",
    "radius_cyl", "length", "volume",
    "branch", "branching_order"
  ))
  )
  cyl
}

#' @keywords internal
#' @noRd
.parse_patch_params <- function(file_path) {
  lines <- readLines(file_path)
  lines <- lines[nzchar(lines)]  # remove empty lines

  start_idx <- which(grepl("^PatchDiam1", lines))
  if (length(start_idx) == 0) stop("PatchDiam1 not found in file.")

  lines <- lines[start_idx:length(lines)]
  lines <- lines[!grepl("^AverageSurfaceCoverage_", lines)]

  params <- list()
  for (line in lines) {
    split_line <- strsplit(line, "\\s+")[[1]]
    name <- split_line[1]
    value <- suppressWarnings(as.numeric(split_line[-1]))
    if (all(is.na(value))) value <- paste(split_line[-1], collapse = " ")
    params[[name]] <- value
  }

  as.data.frame(params, stringsAsFactors = FALSE)
}

#' Save QSM results and patch parameters
#'
#' Writes QSM cylinder data and parameter summaries to tab-delimited text files.
#'
#' @param qsm Output from \code{run_treeqsm()}; a list with \code{qsm} and \code{qsm_pars}.
#' @param name Base name to use for output files.
#' @param output_dir Directory where files are written (defaults to current working directory).
#' @importFrom utils write.table
#' @return Invisibly returns a list with file paths:
#'   \itemize{
#'     \item \code{qsm}: Path to the QSM cylinder file.
#'     \item \code{pars}: Path to the parameter summary file.
#'   }
#' @examples
#' \dontrun{
#' # Run and Load a qsm from a laz file.
#' # ---- Step 1. Define input file  ----
#' # Input file
#' file <- system.file("extdata", "tree_0744.laz", package = "tReeTraits")
#' tree_id <- tools::file_path_sans_ext(basename(file))
#'
#' # ---- Step 2. Run TreeQSM ----
#' # Multiple parameter combinations can be supplied; TreeQSM optimizes across them
#' qsm_result <- run_treeqsm(
#'   file = file,
#'   intensity_threshold = 40000,
#'   resolution = 0.02,
#'   patch_diam1 = c(0.05, 0.1),
#'   patch_diam2min = c(0.04, 0.05),
#'   patch_diam2max = c(0.12, 0.14),
#'   verbose = TRUE
#' )
#'
#' # ---- Step 3. Save results ----
#' write_qsm(
#'   qsm_result,
#'   name = tree_id,
#'   output_dir = tempdir()
#' )
#'
#' # ---- Step 4. Reload QSM ----
#' qsm_path <- file.path(tempdir(), paste0(tree_id, "_qsm.txt"))
#' qsm <- load_qsm(qsm_path)
#'
#' # ---- Step 5. Visualize ----
#' plot_qsm2d(qsm, scale = 50)
#' plot_qsm3d(qsm)}
#' @export
write_qsm <- function(qsm, name, output_dir = getwd()) {
  if (!dir.exists(output_dir)) dir.create(output_dir, recursive = TRUE)

  qsm_file <- file.path(output_dir, paste0(name, "_qsm.txt"))
  pars_file <- file.path(output_dir, paste0(name, "_qsm_pars.txt"))

  # Write cylinder data
  write.table(qsm$qsm, file = qsm_file, row.names = FALSE, sep = "\t", quote = FALSE)

  # Write parameters
  pars <- qsm$qsm_pars
  df <- as.data.frame(t(unlist(pars)))
  colnames(df) <- names(pars)
  utils::write.table(df, file = pars_file, row.names = FALSE, sep = "\t", quote = FALSE)

  message("Outputs written to:\n", qsm_file, "\n", pars_file)
  invisible(list(qsm = qsm_file, pars = pars_file))
}
