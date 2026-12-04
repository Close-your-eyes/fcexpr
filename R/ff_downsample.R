#' Downsample events from flow frames
#'
#' Sample rows of the expression matrix without replacement and update flow frame
#' parameters and keywords. Retained events keep their original order.
#'
#' @param ff flow frame or list of flow frames.
#' @param downsample non-negative finite number. Values greater than 1 specify an
#'   absolute event count; values from 0 to 1 specify a fraction of events.
#'   Counts are rounded down and capped at the number of available events.
#'   A value of 1 retains all events.
#'
#' @returns A flow frame, or a list of flow frames if `ff` is a list.
#' @export
#'
#' @examples
#' \dontrun{
#' set.seed(1)
#' ff <- ff_downsample(ff, downsample = 10000)
#' ff <- ff_downsample(ff, downsample = 0.1)
#' }
ff_downsample <- function(ff, downsample) {
  if (!is.numeric(downsample) || !is.null(dim(downsample)) ||
      length(downsample) != 1L || !is.finite(downsample) || downsample < 0) {
    stop("`downsample` must be a non-negative finite number.", call. = FALSE)
  }

  is_ff_list <- is.list(ff)
  if (!is_ff_list) {
    ff <- list(ff)
  }

  ff <- purrr::map(ff, function(f) {
    n_events <- nrow(f@exprs)
    n_sample <- if (downsample > 1) downsample else n_events * downsample
    n_sample <- min(n_events, floor(n_sample))
    if (n_sample < n_events) {
      rows <- sort(sample.int(n_events, size = n_sample, replace = FALSE))
      f@exprs <- f@exprs[rows, , drop = FALSE]
    }
    return(f)
  })

  ff <- ff_update(ff)
  if (!is_ff_list) {
    ff <- ff[[1L]]
  }
  return(ff)
}
