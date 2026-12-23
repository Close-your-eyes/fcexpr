#' Simulate single-stained flow cytometry data
#'
#' Generates synthetic, uncompensated flow cytometry events for a
#' single fluorochrome based on a fluorescence spillover matrix.
#'
#' @param spill Numeric spillover matrix with fluorochromes as rows
#'   and detector channels as columns, as returned by [muchofluo::spillover_matrix()].
#' @param fluorochrome Name of the fluorochrome to simulate.
#'   If NULL, an unstained control is generated.
#' @param n Number of events to simulate.
#' @param positive_fraction Proportion of positively stained events,
#'   between 0 and 1.
#' @param brightness Median fluorescence intensity of the positive
#'   population in its primary detector.
#' @param log_sd Standard deviation of positive fluorescence intensities
#'   on the natural logarithmic scale.
#' @param background Background fluorescence intensity added to each
#'   detector channel.
#' @param gain Conversion factor from simulated photoelectrons to
#'   fluorescence intensity units, controlling photon-counting noise.
#' @param noise_sd Standard deviation of additive Gaussian electronic
#'   detector noise.
#' @param seed seed for random meta data of flowframe
#'
#' @returns
#' A numeric matrix containing simulated fluorescence intensities,
#' with events as rows and detector channels as columns.
#' The logical attribute `"positive"` indicates which events are
#' positively stained.
#'
#' @details
#' Fluorescence intensities of positive events are sampled from a
#' log-normal distribution and propagated across detector channels
#' using the spillover coefficients of the specified fluorochrome.
#' Background fluorescence, Poisson-distributed photon-counting noise
#' and Gaussian electronic noise are subsequently added.
#'
#' The simulation represents a simplified linear detector model and
#' is not calibrated to a specific flow cytometer.
#'
#' @seealso [muchofluo::spillover_matrix()], [muchofluo::fluorescence_pct()]
#'
#' @export
#' @examples
#' spill <- muchofluo::spillover_matrix(
#'   fluos = c("FITC", "PE"),
#'   filters = c(FITC = "530/30", PE = "585/42"),
#'   lasers = 488
#' )
#'
#' stained <- ff_simulate_single_stain(spill, fluorochrome = "FITC")
#' unstained <- ff_simulate_single_stain(spill)
#'
#' # CantoII example
#' fluos <- c(
#'   "BV421", "BV510",
#'   "FITC", "PE", "PerCP-Cy5.5", "PE-Cy7",
#'   "APC", "APC-Cy7")
#'
#'
#' filters <- c(
#'   BV421         = "450/50",
#'   BV510         = "510/50",
#'   FITC          = "530/30",
#'   PE            = "585/42",
#'   "PerCP-Cy5.5" = "720/100",
#'   "PE-Cy7"      = "780/60",
#'   APC           = "660/20",
#'   "APC-Cy7"     = "780/60")
#'
#' lasers <- c(
#'   405, 405,
#'   488, 488, 488, 488,
#'   633, 633)
#'
#' spill <- muchofluo::spillover_matrix(
#'   fluos = fluos,
#'   filters = filters,
#'   lasers = lasers,
#'   source = "bd")
#'
#' ff_ss <- purrr::map(purrr::set_names(fluos), ~ff_simulate_single_stain(spill, .x))
#' purrr::map(names(ff_ss), function(x) {
#'   flowCore::write.FCS(ff_ss[[x]], file.path("/Users/chris", paste0(x, ".fcs")))
#' })
ff_simulate_single_stain <- function(spill,
                                     fluorochrome = NULL,
                                     n = 10000,
                                     positive_fraction = 0.5,
                                     brightness = 10000,
                                     log_sd = 0.3,
                                     background = 100,
                                     gain = 5,
                                     noise_sd = 20,
                                     seed = 42) {

  # Validate fluorochrome
  if (!is.null(fluorochrome) &&
      !fluorochrome %in% rownames(spill)) {
    stop("Unknown fluorochrome: ", fluorochrome)
  }

  # Initialize true fluorescence intensities
  x <- numeric(n)
  positive <- rep(FALSE, n)

  # Simulate positive and negative populations
  if (!is.null(fluorochrome)) {

    positive <- sample(
      c(TRUE, FALSE),
      size = n,
      replace = TRUE,
      prob = c(positive_fraction, 1 - positive_fraction)
    )

    x[positive] <- rlnorm(
      sum(positive),
      meanlog = log(brightness),
      sdlog = log_sd
    )
  }

  # Calculate expected detector intensities
  if (is.null(fluorochrome)) {

    signal <- matrix(0, nrow = n, ncol = ncol(spill))

  } else {

    signal <- outer(x, spill[fluorochrome, ])
  }

  # Add background
  signal <- signal + background

  # Simulate photon-counting noise
  events <- matrix(
    rpois(length(signal), lambda = as.vector(signal) / gain) * gain,
    nrow = n,
    ncol = ncol(spill)
  )

  # Add electronic detector noise
  events <- events + matrix(
    rnorm(length(events), mean = 0, sd = noise_sd),
    nrow = n,
    ncol = ncol(spill)
  )

  colnames(events) <- colnames(spill)

  # Retain ground truth
  attr(events, "positive") <- positive


  BED <- fcexpr:::random_BTIM_ETIM_DATE(seed = seed + round(stats::rnorm(1,100,50),0))
  events <- cbind(events, matrix(seq(stats::runif(1,0.2,0.9), as.numeric(BED[4]), length.out = nrow(events)), ncol = 1,
                                 dimnames = list(NULL, "Time")))

  kw_par <- fcexpr:::get_kw_and_pars(exprs = events)

  # generate a few random keywords
  kw_par[["keywrd"]][["$OP"]] <- fcexpr:::random_OP(seed = seed + round(stats::rnorm(1,100,50),0))
  kw_par[["keywrd"]][["$FIL"]] <- fcexpr:::random_FIL(seed = seed + round(stats::rnorm(1,100,50),0))
  kw_par[["keywrd"]][["$BTIM"]] <- BED[1]
  kw_par[["keywrd"]][["$ETIM"]] <- BED[2]
  kw_par[["keywrd"]][["$DATE"]] <- BED[3]
  kw_par[["keywrd"]][["$CYT"]] <- "in silico"
  kw_par[["keywrd"]][["FCSversion"]] <- "3"

  ff <- methods::new(
    "flowFrame",
    exprs = events,
    parameters = kw_par[["params"]],
    description = kw_par[["keywrd"]]
  )

  return(ff)
}




