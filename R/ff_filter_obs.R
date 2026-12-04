#' Filter observations from flowframes
#'
#' Remove extreme values that may disturb dimension reduction or plotting
#'
#' @param ff flow frame or list of such
#' @param channels channels to use for filtering, goes into ff_get_channels
#' @param channels_select select channels and remove other
#' @param limits numeric pair of absolute limits applied to all selected channels,
#'   or a named list of numeric pairs with names matching the selected channel names
#' @param limits_include > or >=
#' @param quantiles quantiles to use for filtering (relative by channel and ff)
#'
#' @returns reduced ff
#' @export
#'
#' @examples
#' \dontrun{
#' fflist <- fcexpr::wsp_get_ff(w1,
#'                              FCS.file.folder = file.path(wd, "FCS_files"),
#'                              samples = grep("full", basename(f1[[1]]), value = T),
#'                              population = "Time")
#' ffs <- purrr::map(fflist[[1]], ~.x[[1]][[1]])
#' ffs <- ff_filter_obs(ffs, quantiles = c(0.001,0.999))
#' }
ff_filter_obs <- function(ff,
                          channels = NULL,
                          channels_select = F,
                          limits = c(-Inf, Inf),
                          limits_include = c(F, F),
                          quantiles = c(0, 1),
                          verbose = T) {
  fcexpr:::.ensure_packages(c("brathering"))
  if (!is.list(ff)) {
    ff <- list(ff)
  }

  valid_limits <- function(x) {
    is.numeric(x) && is.null(dim(x)) && length(x) == 2L && !anyNA(x)
  }
  if (is.list(limits)) {
    if (is.null(names(limits)) || anyNA(names(limits)) ||
        any(!nzchar(names(limits))) || anyDuplicated(names(limits))) {
      stop("`limits` must have unique, non-empty channel names.", call. = FALSE)
    }
    if (!all(vapply(limits, valid_limits, logical(1)))) {
      stop("Each element of `limits` must be a numeric pair without missing values.", call. = FALSE)
    }
  } else if (!valid_limits(limits)) {
    stop("`limits` must be a numeric pair or a named list of numeric pairs.", call. = FALSE)
  }

  summary <- purrr::map_dfr(ff, ~ data.frame(n_before = nrow(.x@exprs)), .id = "ff")

  ff <- purrr::map(ff, function(f) {
    chann <- ff_get_channels(ff = f, channels = channels)
    if (is.list(limits) && !setequal(names(limits), unname(chann))) {
      stop("Names of `limits` must match the selected channel names.", call. = FALSE)
    }
    for (i in chann) {
      channel_limits <- if (is.list(limits)) limits[[i]] else limits
      compareMin <- if (limits_include[which.min(channel_limits)]) `>=` else `>`
      compareMax <- if (limits_include[which.max(channel_limits)]) `<=` else `<`
      f@exprs <- f@exprs[which(compareMin(f@exprs[, i], min(channel_limits)) &
                               compareMax(f@exprs[, i], max(channel_limits))), , drop = FALSE]
    }

    f@exprs <- brathering::quantile_filter2(
      x = f@exprs,
      columns = chann,
      columns_select = channels_select,
      quantiles = quantiles
    )

    return(f)
  })


  ff <- ff_update(ff)


  summary <- summary |>
    dplyr::left_join(purrr::map_dfr(ff, ~ data.frame(n_after = nrow(.x@exprs)), .id = "ff"), by = "ff") |>
    dplyr::mutate(diff_abs = n_before - n_after) |>
    dplyr::mutate(diff_rel = round(diff_abs / n_before, 3)) |>
    tibble::as_tibble()

  if (verbose) {
    print(summary, n = Inf)
  }

  attr(ff, "summary") <- summary
  return(ff)
}
