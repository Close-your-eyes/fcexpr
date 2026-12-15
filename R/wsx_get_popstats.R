#' Read data from a flowjo wsp file
#'
#' @param ws path to flowjo workspace or a parsed xml-document (xml2::read_xml(ws))
#' @param return_stats logical whether to return statistics
#' @param groups vector of flowjo group names to consider
#' @param invert_groups logical whether to exclude the selected groups
#' @param lapply_fun function name without quotes; lapply, pbapply::pblapply
#' or parallel::mclapply are suggested; only for legacy method
#' @param strip_data remove extensive internal data of wsp from count data frame
#' @param skip_legacy do not run the legacy method?
#' @param ... additional argument to the lapply function;
#' mainly mc.cores when parallel::mclapply is chosen
#'
#' @return list of data frames of counts and stats
#' @export
#'
#' @examples
#' \dontrun{
#' # find workspaces
#' ws <- list.files(path = wd, pattern = '\\.wsp$', recursive = T, full.names = T)
#' # read counts
#' counts <- wsx_get_popstats(ws = ws[[1]])[["counts"]]
#'
#' # When the script is saved to R_scripts in the experiment folder,
#' # get the absolute path to the folder
#' wd <- dirname(dirname(rstudioapi::getActiveDocumentContext()$path))
#' # find workspaces
#' ws <- list.files(path = wd, pattern = '\\.wsp$', recursive = T, full.names = T)
#' # import the population counts:
#' lst <- wsx_get_popstats(ws = ws[[1]])
#' # plot graph
#' ggraph::ggraph(lst$graph_sample[[1]]) +
#'   ggraph::geom_node_point() +
#'   ggraph::geom_edge_link() +
#'   ggraph::geom_node_label(ggplot2::aes(label = name))
#' }
wsx_get_popstats <- function(ws,
                             groups = NULL,
                             invert_groups = F,
                             return_stats = F,
                             lapply_fun = lapply,
                             strip_data = T,
                             skip_legacy = F,
                             ...) {
  fcexpr:::.ensure_packages(c("waldo"))

  dots <- list(...)

  out <- NULL
  tryCatch(expr = {
    out <- wsx_get_popstats2(ws = ws,
                             groups = groups,
                             invert_groups = invert_groups,
                             return_stats = return_stats,
                             strip_data = strip_data)
  },
  error = function(err) {
    if (skip_legacy) {
      stop(err)
    }
    message("error in wsx_get_popstats2:")
    print(err)
    message("try legacy method.")
  })

  if (skip_legacy) {
    return(out)
  }

  out_legacy <- tryCatch(expr = {
    suppressMessages(expr = {
      wsx_get_popstats_legacy(ws = ws,
                              groups = groups,
                              invert_groups = invert_groups,
                              return_stats = return_stats,
                              strip_data = strip_data,
                              lapply_fun = lapply_fun,
                              ...)
    })
  },
  error = function(err) {
    message("error in wsx_get_popstats_legacy:")
    print(err)
    return(NULL)
  })

  if (is.null(out_legacy)) {
    return(NULL)
  }


  res <- 1
  if (!is.null(out)) {
    cols <- c("FileName", "PopulationFullPath", "Population", "Count", "ParentCount", "identity")
    res <- waldo::compare(x <- dplyr::select(out_legacy[["counts"]], dplyr::all_of(cols)) |> dplyr::arrange(FileName,identity,PopulationFullPath,Count),
                          y <- dplyr::select(out[["counts"]], dplyr::all_of(cols)) |> dplyr::arrange(FileName,identity,PopulationFullPath,Count))

    if (length(res)) {
      message("Found differences between new and legacy method. Returning legacy.
            You may report that workspace to vonskopnik@pm.me.")
    }
  }

  # out1 <- out[["counts"]] |> dplyr::filter(grepl("0041", FileName))
  # out2 <- out_legacy[["counts"]] |> dplyr::filter(grepl("0041", FileName))

  # zz <- dplyr::left_join(dplyr::filter(x, grepl("0022", FileName)),
  #                        dplyr::filter(y, grepl("0022", FileName)), by = c("FileName", "identity", "Count"))

  if (!length(res)) {
    return(out)
  } else {
    return(out_legacy)
  }
}
