#' Get center of mass from tree bole segments QSM (X, Y, Z)
#'
#' This function calculates the center of mass/volume from a QSM
#' by estimating the centroid of cylinder locations, each weighted
#' by their volume. Only trunk sections are included (e.g., `branching_order == 0`).
#' For center of mass, assumes constant density
#' within segments.
#' @param qsm qsm object loaded from `[load_qsm]`.
#' @importFrom dplyr filter mutate summarize
#' @importFrom stats weighted.mean
#' @return A tibble with one row and three numeric columns:
#' \describe{
#'   \item{X}{Volume-weighted X coordinate of the trunk center of mass (m).}
#'   \item{Y}{Volume-weighted Y coordinate of the trunk center of mass (m).}
#'   \item{Z}{Volume-weighted Z coordinate of the trunk center of mass (m).}
#' }
#' @examples
#' qsm_file = system.file("extdata", "tree_0744_qsm.txt", package='tReeTraits')
#' qsm = load_qsm(qsm_file)
#' print(get_center_of_mass(qsm))
#' @export
get_center_of_mass = function(qsm) {
  qsm = dplyr::filter(qsm, .data$branching_order == 0)
  qsm = dplyr::mutate(qsm,
                      X.mid = (.data$startX + .data$endX)/2,
                      Y.mid = (.data$startY + .data$endY)/2,
                      Z.mid = (.data$startZ + .data$endZ)/2)
  centroid = dplyr::summarize(qsm,
                              X = stats::weighted.mean(.data$X.mid, .data$volume),
                              Y = stats::weighted.mean(.data$Y.mid, .data$volume),
                              Z = stats::weighted.mean(.data$Z.mid, .data$volume))
  return(centroid)
}


#' Get internode distances between primary branches from a QSM
#'
#' This function estimates the internode distance between primary branches
#' from a QSM. It filters out all primary branches `branching_order == 1`
#' calculates their attachment points (Z) to the trunk, and then
#' returns the distances betweent the branches
#' @param qsm a QSM loaded using `[load_qsm()]`.
#' @param min_diam numeric - minimum diameter (in cm) to include branch
#' @importFrom dplyr filter mutate arrange
#' @return A numeric vector of internode distances (m) between consecutive
#' primary branches that meet the diameter threshold. Returns `NA` if fewer
#' than two qualifying primary branches are present.
#' @examples
#' qsm_file = system.file("extdata", "tree_0744_qsm.txt", package='tReeTraits')
#' qsm = load_qsm(qsm_file)
#' inodes = internode_distances(qsm)
#' print(inodes)
#' median(inodes)
#' @export
internode_distances = function(qsm, min_diam = 2) {
  x = get_primary_branches(qsm)
  x = dplyr::arrange(x, .data$ht_m)
  x = dplyr::filter(x, .data$diam_cm >= min_diam)
  x = dplyr::mutate(x, diff = NA)
  if(nrow(x) < 2) return(NA) #requires 2 branches to calculate
  for(i in 2:nrow(x)) {x$diff[i] = x$ht_m[i]-x$ht_m[i-1]}
  return(x$diff[-1])
}


#' Get Branch size distribution from a QSM
#'
#' This function outputs the volume (in mL) distribution of branches across
#' different branch diameter classes (in cm). Outputs a table that can be used
#' in other functions to find branch_skewness or branch_volume_weighted_stats()
#' @param qsm -- a QSM loaded using `[load_qsm()]`.
#' @param breaks numeric -- a vector of diameter classes (in cm) by which to
#'   summarize branch volume. If `NULL` the branch of branch sizes will be
#'   distributed across 1 cm bins.
#' @param plot boolean -- indicates whether the branch diameter distribution
#'   should be plotted as a histogram.
#' @importFrom dplyr filter summarize group_by
#' @importFrom graphics plot
#' @return A tibble summarizing branch volume by diameter class with columns:
#' \describe{
#'   \item{diameter_cm}{Factor indicating the diameter class (cm).}
#'   \item{midpoint}{Numeric midpoint (cm) of each diameter class.}
#'   \item{volume_mL}{Total branch volume (mL) within the class.}
#' }
#' Returns `NA` if fewer than two branch cylinders are present.
#' @examples
#' qsm_file = system.file("extdata", "tree_0744_qsm.txt", package='tReeTraits')
#' qsm = load_qsm(qsm_file)
#' branch_distribution = branch_size_distribution(qsm, plot=TRUE)
#' print(branch_distribution)
#'
#' #volume-weighted mean
#' branch_volume_weighted_stats(qsm, FUN = function(x) mean(x))
#'
#' #volume-weighted median
#' branch_volume_weighted_stats(qsm, FUN = function(x) median(x))
#'
#' # volume-weighted skewness
#' branch_volume_weighted_stats(qsm, FUN = function(x) 3*(mean(x) - median(x)) / sd(x))
#' @export
branch_size_distribution = function(qsm, breaks = NULL, plot=TRUE) {
  # Summarize primary branch attachment points
  qsm = dplyr::filter(qsm, .data$branching_order > 0)
  if(nrow(qsm) < 2) return(NA) # need multiple branches to get a distribution
  qsm$volume_mL = qsm$volume * 100*100*100
  qsm$diam_cm = qsm$radius_cyl*200
  qsm$midpoint = ceiling(qsm$diam_cm) - 0.5
  if(is.null(breaks)) {breaks = seq(0, floor(max(qsm$diam_cm)) + 1, by = 1)}
  qsm$diameter_cm = cut(qsm$diam_cm, breaks= breaks)
  qsm = dplyr::summarize(dplyr::group_by(qsm,.data$diameter_cm), midpoint = .data$midpoint[1], volume_mL = sum(.data$volume_mL))
  if(plot) graphics::barplot(volume_mL ~ midpoint, data=qsm, xlab='Branch diameter (cm)', ylab='Total volume (mL)')
  return(qsm)
}


#' Calculate volume weighted branch statistics
#'
#' This function calculates statistics on branch diameters weighted by the
#' volume of branches of that size based on outputs from
#'  `branch_size_distribution()`. The user defined function `FUN` can take
#'  any form of f(x) where x is a vector of diameters of length 1 for every
#'  mL of volume of that branch size class. See Details for recommended values
#'  for `FUN`.
#'  #Details
#'  Values of central tendency are recommended, but not variance since the
#'  weighted means are simulated.
#'
#'  Recommended values of `FUN` are:
#'
#'  Mean
#'  FUN = function(x) mean(x)
#'
#'  Median
#'  FUN = function(x) median(x)
#'
#'  Skewness
#'  FUN = function(x) 3*(mean(x) - median(x)) / sd(x)
#' @param qsm a QSM loaded using `[load_qsm()]`.
#' @param breaks numeric -- a vector of diameter classes (in cm) by which to
#' summarize branch volume. If `NULL` the branch of branch sizes will be
#' distributed across 1 cm bins.
#' @param FUN function -- central tendency function to be weighted based on
#' branch volume.
#' @return A numeric value representing the volume-weighted statistic
#' calculated by `FUN` across branch diameter classes.
#' @examples
#' qsm_file = system.file("extdata", "tree_0744_qsm.txt", package='tReeTraits')
#' qsm = load_qsm(qsm_file)
#' branch_distribution = branch_size_distribution(qsm, plot=TRUE)
#' print(branch_distribution)
#'
#' #volume-weighted mean
#' branch_volume_weighted_stats(qsm, FUN = function(x) mean(x))
#'
#' #volume-weighted median
#' branch_volume_weighted_stats(qsm, FUN = function(x) median(x))
#'
#' # volume-weighted skewness
#' branch_volume_weighted_stats(qsm, FUN = function(x) 3*(mean(x) - median(x)) / sd(x))
#' @export
branch_volume_weighted_stats = function(qsm, breaks=NULL, FUN = function(x) mean(x)) {
  stopifnot(is.function(FUN))
  x = branch_size_distribution(qsm, plot=FALSE, breaks=breaks)
  x = lapply(1:nrow(x), function(i) rep(x$midpoint[i], round(x$volume_mL[i])))
  x = do.call('c', x)
  return(FUN(x))
}

#' Extract primary branches from a QSM
#'
#' Extract primary branches from a QSM by filtering out the the trunk,
#' and identifying all cylinders where `branching_order == 1` and
#' are attached to the trunk. Returns a tibble containing the
#' basal diameter and height of attachment points.
#' @param qsm a QSM loaded using `[load_qsm()]`.
#' @importFrom dplyr filter reframe
#' @return A tibble with one row per primary branch containing:
#' \describe{
#'   \item{section}{Character string ("branches").}
#'   \item{diam_cm}{Basal diameter of the branch (cm).}
#'   \item{ht_m}{Height of branch attachment (m).}
#'   \item{volume}{Placeholder column (currently `NA`).}
#' }
#' @examples
#' qsm_file = system.file("extdata", "tree_0744_qsm.txt", package='tReeTraits')
#' qsm = load_qsm(qsm_file)
#' primary_branches = get_primary_branches(qsm)
#' #number of primary branches
#' nrow(primary_branches)
#' @export
get_primary_branches = function(qsm)
{
  # Summarize primary branch attachment points
  trunk_qsm = dplyr::filter(qsm, .data$branching_order == 0)
  branch_qsm = dplyr::filter(qsm, .data$branching_order == 1)
  primary_branches = dplyr::filter(branch_qsm, .data$parent_ID %in% trunk_qsm$cyl_ID)
  branches = dplyr::reframe(primary_branches,
                            section = 'branches',
                            diam_cm = .data$radius_cyl*200,
                            ht_m = .data$startZ*1,
                            volume = NA)
  return(branches)
}


#' Volume distribution from QSM
#'
#' This function estimates tree volume and its vertical distribution
#' from a QSM. The function separates the QSM into (1) trunk sections
#' (2) terminus (top of trunk < 4 cm dbh), and (3) primary branches.
#' The function divides trunk into segments defined by `segment_size`, calculates QSM volume,
#' For tree portions identified as branches the function only returns
#' the diameter. Both of these can be used in mass-volume equations
#' as needed.
#' @param qsm a QSM loaded using `[load_qsm()]`.
#' @param terminus_diam_cm numeric - trunk diameter at which it is treated as a branch.
#' @param segment_size numeric length of trunk segments in which to summarize volume.
#' @return A tibble describing vertical volume distribution with columns:
#' \describe{
#'   \item{section}{Tree component ("trunk", "terminus", or "branches").}
#'   \item{diam_cm}{Diameter (cm) of the segment or branch.}
#'   \item{ht_m}{Height (m) of the segment midpoint or branch attachment.}
#'   \item{volume}{Total volume (m^3) of the segment (trunk and terminus only;
#'   `NA` for branches).}
#' }
#' @examples
#' qsm_file = system.file("extdata", "tree_0744_qsm.txt", package='tReeTraits')
#' qsm = load_qsm(qsm_file)
#' volume = qsm_volume_distribution(qsm)
#' print(volume)
#' plot(volume~ht_m, data=volume, type='l', xlab='height (m)', ylab='Volume (m3)')
#' @importFrom dplyr filter group_by summarize reframe
#' @importFrom stats weighted.mean
#' @importFrom utils tail
#' @export
qsm_volume_distribution = function(qsm, terminus_diam_cm = 4, segment_size=0.5) {
  # Identify Trunk sections
  trunk_qsm = dplyr::filter(qsm, .data$branching_order == 0)
  terminal_branch.ht = max(dplyr::filter(trunk_qsm, .data$radius_cyl > terminus_diam_cm/200)$startZ)
  trunk = dplyr::filter(trunk_qsm, .data$startZ <= terminal_branch.ht)
  #Divide trunk into  sections/chunks and estimate mass of each.
  trunk$ht = trunk$startZ - trunk$startZ[1]
  trunk$midpt = apply(trunk[,c('startZ', 'endZ')],1, mean)
  section_hts = seq(0,max(trunk$ht),by=segment_size)
  if(max(trunk$ht) > max(section_hts)) section_hts = c(section_hts, utils::tail(section_hts,1)+segment_size)
  trunk$section = as.numeric(cut(trunk$ht, section_hts, right=FALSE))
  trunk = dplyr::summarize(dplyr::group_by(trunk, .data$section),
                           diam_cm = stats::weighted.mean(.data$radius_cyl, .data$volume)*200,
                           ht_m = stats::weighted.mean(.data$midpt, .data$volume),
                           volume = sum(.data$volume))
  trunk$section = 'trunk'

  #Summarize terminal section
  terminus = dplyr::filter(trunk_qsm, .data$startZ > terminal_branch.ht)
  if(nrow(terminus) == 0 ) {
    terminus = trunk[NULL,]
  } else {
    terminus$midpt = apply(terminus[,c('startZ', 'endZ')],1, mean)
    terminus = dplyr::summarize(terminus, section = 'terminus',
                                diam_cm = .data$radius_cyl[which.min(.data$startZ)]*200,
                                ht_m = stats::weighted.mean(.data$midpt, .data$volume),
                                volume = sum(.data$volume))
  }


  # Summarize primary branch attachment points
  branch_qsm = dplyr::filter(qsm, .data$branching_order == 1)
  primary_branches = dplyr::filter(branch_qsm, .data$parent_ID %in% trunk_qsm$cyl_ID)
  branches = dplyr::reframe(primary_branches,
                            section = 'branches',
                            diam_cm = .data$radius_cyl*200,
                            ht_m = .data$startZ*1,
                            volume = NA)

  output = rbind(trunk, terminus, branches)
  return(output)
}

#' Fit taper equation to QSM
#'
#' This function fits a taper equation to trunk sections of a QSM using
#' the Kozak Model (2002, 2007).
#'
#' The normalized Kozak equation is:
#' \deqn{d(h)/D = a_0 + a_1(h/H) + a_2(h/H)^2 + a_3(h/H)^3}
#'
#' where \eqn{d(h)} is diameter at height \eqn{h}, \eqn{D} is DBH, and \eqn{H}
#' is total tree height. Both diameter and height are normalized to create
#' dimensionless ratios.
#'
#' The function groups QSM cylinders into segments of `segment_size` up to
#' `terminus_diam_cm` which is the minimum diameter at which the trunk ends.
#'
#' @param qsm a QSM loaded using `[load_qsm()]`.
#' @param dbh numeric -- DBH in cm, required to fit Kozak model. Not calculated
#' from QSM to avoid conflict with other more accurate measurement methods
#' (e.g., `get_DBH`).
#' @param terminus_diam_cm numeric -- the minimum trunk diameter (cm) below which
#' the trunk is no longer considered. Default is 4 cm.
#' @param segment_size numeric -- the length of segments (m) that QSM cylinders
#' are grouped into. Default is 0.25 m.
#' @param plot boolean -- indicates whether model output should be plotted. Plots
#' are found in the output list as object$plot, regardless of this setting.
#' @param start_a0 numeric -- starting value for a0 parameter in nls fitting. Default is 1.
#' @param start_a1 numeric -- starting value for a1 parameter in nls fitting. Default is -1.3.
#' @param start_a2 numeric -- starting value for a2 parameter in nls fitting. Default is 3.
#' @param start_a3 numeric -- starting value for a3 parameter in nls fitting. Default is -5.
#' @importFrom dplyr select filter
#' @importFrom ggplot2 ggplot aes geom_point theme_bw labs geom_line theme
#' @importFrom ggplot2 element_blank lims
#' @importFrom stats coef predict nls cor resid
#' @return A list with components:
#' \describe{
#'   \item{data}{Tibble of trunk segment heights and observed diameters used in model fitting.}
#'   \item{plot}{A `ggplot2` object showing observed diameters and fitted taper curve.}
#'   \item{results}{Data frame containing fitted Kozak parameters (`a0`–`a3`),
#'   coefficient of determination (`r2`), and root mean squared error (`rmse`).}
#' }
#' @examples
#' qsm_file = system.file("extdata", "tree_0744_qsm.txt", package='tReeTraits')
#' qsm = load_qsm(qsm_file)
#' fit_taper_Kozak(qsm, dbh = 13.8)
#' 
#' # For a stubborn tree, try different starting values:
#' fit_taper_Kozak(qsm, dbh = 13.8, start_a0 = 0.9, start_a1 = -1, start_a2 = 2, start_a3 = -3)
#' @export
#'
fit_taper_Kozak = function(qsm, dbh, terminus_diam_cm = 4, segment_size = 0.25, plot = TRUE,
                           start_a0 = 1, start_a1 = -1.3, start_a2 = 3, start_a3 = -5) {
  # Extract trunk taper data using specified terminus diameter and segment size
  taper = qsm_volume_distribution(qsm, terminus_diam_cm = terminus_diam_cm, segment_size = segment_size)
  taper = dplyr::select(dplyr::filter(taper, .data$section == 'trunk'), .data$ht_m, .data$diam_cm)
  
  # Get total tree height
  H = max(qsm$endZ)
  
  # Create normalized variables
  taper$d_norm = taper$diam_cm / dbh
  taper$h_norm = taper$ht_m / H
  
  # Fit normalized Kozak equation: d/D = a0 + a1*(h/H) + a2*(h/H)^2 + a3*(h/H)^3
  d = d_norm ~ a0 + a1 * h_norm + a2 * h_norm^2 + a3 * h_norm^3
  
  # Prediction function (returns actual diameter in cm)
  f = function(a0, a1, a2, a3, ht_m) {
    h_norm = ht_m / H
    (a0 + a1 * h_norm + a2 * h_norm^2 + a3 * h_norm^3) * dbh
  }
  
  # Fit model with user-specified starting values
  mod = tryCatch({
    stats::nls(d, data = taper, 
               start = list(a0 = start_a0, a1 = start_a1, 
                           a2 = start_a2, a3 = start_a3),
               control = list(maxiter = 100, warnOnly = TRUE))
  }, error = function(e) {
    # Fallback: try minpack.lm which is more robust
    minpack.lm::nlsLM(d, data = taper,
                      start = list(a0 = start_a0, a1 = start_a1,
                                  a2 = start_a2, a3 = start_a3))
  })
  
  # Calculate fit statistics using actual diameters
  pred_diam = stats::predict(mod) * dbh
  r2 = stats::cor(taper$diam_cm, pred_diam)^2
  rmse = sqrt(mean((taper$diam_cm - pred_diam)^2))
  
  # Store results
  results = as.data.frame(t(stats::coef(mod)))
  results$r2 = r2
  results$rmse = rmse
  
  # Generate fitted curve
  Hs = seq(0, H, by = 0.1)
  modfit = data.frame(
    ht_m = Hs,
    diam_cm = f(results$a0, results$a1, results$a2, results$a3, Hs)
  )
  
  # Create plot
  myPlot = suppressWarnings(
    ggplot2::ggplot(taper, ggplot2::aes(x = .data$ht_m, y = .data$diam_cm)) +
      ggplot2::geom_point() +
      ggplot2::geom_line(data = modfit) +
      ggplot2::lims(y = c(0, max(modfit$diam_cm)), x = c(0, H)) +
      ggplot2::theme_bw() +
      ggplot2::labs(x = 'Height (m)', y = 'Diameter (cm)') +
      ggplot2::theme(panel.grid = ggplot2::element_blank())
  )
  
  if (plot) suppressWarnings(print(myPlot))
  
  output = list(data = taper, plot = myPlot, results = results)
  return(output)
}

#' Horizontal offset of center of mass from QSM
#'
#' This function extracts the horizontal distance between the base of a tree and
#' the center of a tree from a QSM. The function takes the coordinate of the
#' lowest QSM segment, and the center of mass, and finds the horizontal
#' distance between them.
#' @param qsm a QSM loaded using `[load_qsm()]`.
#' @importFrom stats dist
#' @return A single numeric value giving the horizontal distance (m)
#' between the base of the tree and the volume-weighted center of mass.
#' @examples
#' qsm_file = system.file("extdata", "tree_0744_qsm.txt", package='tReeTraits')
#' qsm = load_qsm(qsm_file)
#' print(get_center_of_mass(qsm))
#' print(get_com_offset(qsm))
#' @export
get_com_offset = function(qsm) {
  #get XY of lowest segmented
  coord_base = qsm[which.min(qsm$startZ),][, c('startX', 'startY', 'startZ')]
  coord_com = get_center_of_mass(qsm)
  #return horizontal distance between points
  coords = matrix(c(coord_base[1,1:2], coord_com[1,1:2]), nrow=2, byrow = TRUE)
  offset = as.numeric(stats::dist(coords))
  return(offset)
}


#' Calculate tree sweep from straight line from QMS
#'
#' This function calculates tree sweep from a QSM. Starting with an idealized
#' vector of a straight tree (straight line from top to bottom QSM segment)
#' the function caclucates devations of points along the trunk from the
#' idealized vector. It resturns sweep from each QSM segment so that
#' summary statistics can be computed by the user. See also `get_stem_deflection()`
#' @param qsm QSM loaded using `[load_qsm()]`.
#' @param terminus_diam_cm numeric -- the trunk diameter at which is no longer
#' considered trunk
#' @return A data frame with columns:
#' \describe{
#'   \item{Height}{Height (m) of each trunk segment midpoint.}
#'   \item{sweep}{Perpendicular deviation (m) from the idealized straight stem line.}
#' }
#' @param plot boolean -- indicates whether graph of sweep should be plotted.
#' @importFrom dplyr filter mutate
#' @examples
#' qsm_file = system.file("extdata", "tree_0744_qsm.txt", package='tReeTraits')
#' qsm = load_qsm(qsm_file)
#' print(get_center_of_mass(qsm))
#' print(get_com_offset(qsm))
get_stem_sweep = function(qsm, terminus_diam_cm = 4, plot=TRUE) {
  bole = dplyr::filter(qsm, .data$branching_order==0 & .data$radius_cyl > terminus_diam_cm/200)

  # Setup endpoints for tilt and sweep reference line
  endpoint_segments = c(which.min(bole$startZ), which.max(bole$endZ))
  bottom = as.numeric(bole[endpoint_segments[1], c('startZ','startY', 'startZ')])
  top = as.numeric(bole[endpoint_segments[2], c('endX','endY', 'endZ')])
  endpoints = matrix(c(bottom, top), nrow=2, byrow=TRUE)
  colnames(endpoints) = c('X','Y','Z')

  # Calculate sweep
  trunk_pts = dplyr::mutate(bole, X = (.data$startX + .data$endX)/2,
                            Y = (.data$startY + .data$endY)/2,
                            Z = (.data$startZ + .data$endZ)/2, .keep='none')

  # function to get vector length
  length = function(x) sqrt(sum(x^2))
  # calculate projection of trunk point onto idealized vector, and get distance
  # between them "sweep"
  #https://www.youtube.com/watch?v=_XcDo2FNRe0

  sweep_vector = function(p) {
    a = apply(endpoints, 2, diff) #idealized vector
    b = p - endpoints[1,] #vector from tree base to point p
    proj = sum(a*b)/length(a) #projection of b onto a
    sweep = sqrt(length(b)^2 - proj^2) #distance from projected line to trunk point
    return(sweep)
  }
  sweep = apply(trunk_pts, 1, sweep_vector)
  sweep = data.frame(Height = as.numeric(trunk_pts$Z), sweep = sweep)
  if(plot) plot(sweep ~ Height, data = sweep, type='l', xlab = 'Sweep (m)', ylab = 'Height (m)')
  return(sweep)
}


#' Get tree tilt from QSM
#'
#' This function calculates tilt of a tree from a QSM. The function identifies
#' the upper and lower extreme segments of the QMS (trunk sections only) and
#' computes a vector between them, and returns the devation of that angle
#' from directly vertical.
#' @param qsm a QSM loaded using `[load_qsm()]`.
#' @param terminus_diam_cm numeric - trunk diameter at which it is treated as a branch.
#' @importFrom dplyr filter
#' @importFrom stats dist
#' @return A single numeric value giving stem tilt in degrees from vertical.
#' @examples
#' qsm_file = system.file("extdata", "tree_0744_qsm.txt", package='tReeTraits')
#' qsm = load_qsm(qsm_file)
#' get_stem_tilt(qsm)
#' @export
get_stem_tilt = function(qsm, terminus_diam_cm = 4) {
  #extract tree bole
  bole = dplyr::filter(qsm, .data$branching_order==0 & .data$radius_cyl > terminus_diam_cm/200)
  # Setup endpoints for tilt and sweep reference line
  endpoint_segments = c(which.min(bole$startZ), which.max(bole$endZ))
  bottom = as.numeric(bole[endpoint_segments[1], c('startZ','startY', 'startZ')])
  top = as.numeric(bole[endpoint_segments[2], c('endX','endY', 'endZ')])
  endpoints = matrix(c(bottom, top), nrow=2, byrow=TRUE)
  colnames(endpoints) = c('X','Y','Z')
  #get straight line tilt
  tilt = as.vector(acos(diff(endpoints[,'Z'])/ stats::dist(endpoints)) * 180/pi)
  return(tilt)
}


#' Load and Validate a QSM File
#'
#' Reads a Quantitative Structure Model (QSM) file from disk and checks
#' that it includes all required columns. If any expected columns are missing,
#' the function stops with an informative error message.
#'
#' @details
#' `cyl_ID` is the 1-based cylinder number. `parent_ID` and `extension_ID` give
#' the `cyl_ID` of the parent and of the next cylinder along the same branch,
#' and are `0` where there is none.
#'
#' @param path Character string giving the path to a QSM text file.
#' @importFrom readr read_delim
#' @return A tibble containing the QSM data.
#' @export
#' @return A tibble containing the QSM data with validated required columns:
#' `startX`, `startY`, `startZ`, `endX`, `endY`, `endZ`,
#' `cyl_ID`, `parent_ID`, `extension_ID`,
#' `radius_cyl`, `length`, `volume`, and `branching_order`.
#' An error is thrown if any required columns are missing.
#' @examples
#' qsm_path = system.file('extdata', 'tree_0744_qsm.txt', package='tReeTraits')
#' qsm <- load_qsm(qsm_path)
#' plot_qsm2d(qsm, scale=50)
load_qsm <- function(path) {
  # Required column names
  required_cols <- c(
    "startX", "startY", "startZ",
    "endX", "endY", "endZ",
    "cyl_ID", "parent_ID", "extension_ID",
    "radius_cyl", "length", "volume", "branching_order"
  )

  # Read data
  qsm <- readr::read_delim(path, show_col_types = FALSE)

  # Check for missing columns
  missing_cols <- setdiff(required_cols, names(qsm))

  if (length(missing_cols) > 0) {
    stop(
      "QSM file is missing required columns: ",
      paste(missing_cols, collapse = ", "),
      call. = FALSE
    )
  }

  return(qsm)
}
