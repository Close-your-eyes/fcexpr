#' Plot channel densities from a flowFrame
#'
#' Plot kernel density estimates for selected flow cytometry channels,
#' with a log10 x-axis and one facet per channel.
#'
#' @param ff A \code{flowCore::flowFrame} containing event measurements.
#' @param channels A character vector of regular expression patterns matched
#'   against channel names. Matching is case-insensitive, and patterns are
#'   combined using \code{|}. Defaults to \code{c("FSC", "SSC", "Time")}.
#' @param channels_invert A logical scalar. If \code{TRUE}, exclude channels
#'   matching any pattern in \code{channels}. If \code{FALSE}, retain only
#'   matching channels. Defaults to \code{TRUE}.
#' @param color
#' @param voltages
#'
#' @details
#' Channel names are taken from the expression matrix, rather than marker
#' descriptions. Patterns match any part of a channel name unless anchored
#' using \code{^} or \code{$}.
#'
#' The log10 transformation is applied before density estimation. Each
#' selected channel needs at least two finite, strictly positive measurements
#' to estimate a density. Nonpositive or nonfinite measurements may produce
#' warnings and are omitted from density estimation.
#'
#' Facets share the same x- and y-axis scales.
#'
#' @returns A \code{ggplot} object with one density panel per selected channel.
#'
#' @export
#'
#' @examples
#'\dontrun{
#' ff <- flowCore::flowFrame(
#'   exprs = matrix(
#'     stats::rlnorm(3000, meanlog = 5),
#'     ncol = 3,
#'     dimnames = list(NULL, c("FSC-A", "SSC-A", "FL1-A"))
#'   )
#' )
#'
#' # Exclude scatter and time channels.
#' ff_plot_ch_dens(ff)
#'
#' # Retain channels whose names begin with "FL".
#' ff_plot_ch_dens(ff, channels = "^FL", channels_invert = FALSE)
#'
#' # get voltages
#' v1 <- fcexpr::fcs_get_voltages(files1) |>
#'   dplyr::select(N, V, FileName) |>
#'   dplyr::mutate(source = "df1") |>
#'   dplyr::rename("name" = N)
#' v2 <- fcexpr::fcs_get_voltages(files2) |>
#'   dplyr::select(N, V, FileName) |>
#'   dplyr::mutate(source = "df2") |>
#'   dplyr::rename("name" = N)
#' v3 <- fcexpr::fcs_get_voltages(files3) |>
#'   dplyr::select(N, V, FileName) |>
#'   dplyr::mutate(source = "df3") |>
#'   dplyr::rename("name" = N)
#' v123 <- dplyr::bind_rows(list(v1,v2,v3)) |>
#'   dplyr::mutate(FileName = gsub("\\.fcs", "", FileName))
#' v123 <- split(v123, v123$FileName)
#'
#' plots <- purrr::map(purrr::set_names(names(ff1)), function(x) {
#'   ff_plot_ch_dens(dfx |> dplyr::filter(dye == x) |> dplyr::select(-dye),
#'                   voltages = v123[[x]],
#'                   color = "source")
#' })
#' }
ff_plot_ch_dens <- function(
    ff,
    channels = c("FSC", "SSC", "Time"),
    channels_invert = TRUE,
    color = NULL,
    voltages = NULL) {

  # voltages is brittle

  if (inherits(ff, "flowFrame")) {
    df <- as.data.frame(flowCore::exprs(ff), check.names = FALSE)
  } else if (inherits(ff, "data.frame")) {
    df <- ff
  } else {
    stop("ff must be flowframe or dataframe.")
  }


  selected_channels <- grep(
    pattern = paste(channels, collapse = "|"),
    x = names(df),
    ignore.case = TRUE,
    invert = channels_invert,
    value = TRUE
  )

  if (length(selected_channels) == 0L) {
    stop("No channels remain after channel selection.", call. = FALSE)
  }

  df <- df[, selected_channels, drop = FALSE]

  if (is.null(color)) {
    df <- tidyr::pivot_longer(
      df,
      cols = dplyr::everything(),
      names_to = "name",
      values_to = "value"
    )

    plot <- ggplot2::ggplot(df, ggplot2::aes(x = value)) +
      ggplot2::geom_density() +
      ggplot2::scale_x_log10() +
      ggplot2::facet_wrap(ggplot2::vars(name))
  } else {

    df <- tidyr::pivot_longer(
      df,
      cols = -dplyr::all_of(color),
      names_to = "name",
      values_to = "value"
    )


    plot <- ggplot2::ggplot(df, ggplot2::aes(x = value)) +
      ggplot2::geom_density(ggplot2::aes(color = !!rlang::sym(color))) +
      ggplot2::scale_x_log10() +
      ggplot2::facet_wrap(ggplot2::vars(name))

  }

  if (!is.null(voltages)) {
    voltages <- voltages |>
      dplyr::filter(name %in% selected_channels) |>
      dplyr::filter(source %in% df$source)
    temp <- data.frame(source = unique(voltages$source),
                       y = seq(0.5, by = 0.5, length.out = length(unique(voltages$source))))
    voltages <- voltages |> dplyr::left_join(temp, by = "source")
    plot <- plot +
      ggplot2::geom_text(data = voltages,
                         ggplot2::aes(label = V, x = 9e4, y = y, color = !!rlang::sym(color)))

  }

  return(plot)

}
