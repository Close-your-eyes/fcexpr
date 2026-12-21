#' Get keywords from a flowjo workspace
#'
#' Keywords that are annotated in a flowjo workspace only exist in that very workspace. They are not hard-coded into the respective FCS files, as long as you do not re-export them.
#' This behavior is part of flowjos philosophy not to alter the FCS files. So, the keywords that you add in workspace are like a mask on top of entries in the FCS files.
#' When the workspace is lost though or the connection of samples in the workspace and FCS files gets corrupted your keyword-annotation is lost.
#' Also, when you decide to put the same FCS files into another workspace the keywords will not be transferred.
#'
#'
#' @param ws a path to a workspace or a the parsed xml document (xml2::read_xml(ws))
#' @param return how to return keywords: data.frame with 2 column or named vector?
#' @param lapply_fun function name without quotes; lapply, pbapply::pblapply or parallel::mclapply are suggested
#' @param keywords which keywords to return
#' @param ... ... additional argument to the lapply function; mainly mc.cores when parallel::mclapply is chosen
#' @param samples FileName as on disk
#' @param verbose print messages?
#' @param key_by
#'
#' @return a list of data.frames. one list entry for each sample, each row of data.frame representing one keyword
#' @export
#'
#' @examples
#' \dontrun{
#' # ws is the path to a flowjo workspace to extract keywords from
#' k <- fcexpr:::wsx_get_keywords(ws)
#' # make it a data.frame
#' kk <- do.call(rbind, k)
#' # create a FileName-column
#' kk$FileName <- rep(names(k), sapply(k,nrow))
#' # do not use kk$FileName <- rownames(kk) as rownames have a suffix to make them unique
#' # select keywords and make it a wider data.frame for subsequent joining with the sampledescription
#' kk <- kk[which(kk$name %in% c("$CYT", "$OP")),]
#' kk <- tidyr::pivot_wider(kk, names_from = name, values_from = value)
#' # make valid column names (general)
#' names(kk) <- make.names(names(kk))
#' # or in this special case
#' names(kk) <- gsub("\\$", "", names(kk))
#' # sd is your sampledescription
#' sd <- dplyr::left_join(sd, kk, by = "FileName")
#' }
wsx_get_keywords <- function(ws,
                             keywords = NULL,
                             return = c("data.frame", "vector"),
                             lapply_fun = lapply,
                             samples = NULL,
                             verbose = T,
                             key_by = c("FlowJoFileName", "sampleID"),
                             ...) {

  ws <- check_ws(ws)
  lapply_fun <- match.fun(lapply_fun)

  key_by <- rlang::arg_match(key_by)
  return <- rlang::arg_match(return, multiple = T)

  k_return <- lapply_fun(xml2::xml_children(xml2::xml_child(ws, "SampleList")), function(x) {

    keys <- xml2::xml_attrs(xml2::xml_contents(xml2::xml_child(x, "Keywords")))
    keys <- stats::setNames(sapply(keys, "[", 2), sapply(keys, "[", 1))

    if (!is.null(keywords)) {
      keys <- keys[which(names(keys) %in% keywords)]
    }

    if (length(keys) == 0) {
      keys <- NULL
    } else {
      keys <- trimws(keys)
    }

    if ("data.frame" %in% return && !is.null(keys)) {
      keysdf <- tibble::enframe(keys)
      if (length(return) == 1) {
        return(keysdf)
      } else {
        return(list(vec = keys, df = keysdf))
      }
    }
    return(keys)
  }, ...)

  # names(k_return) <- basename(xml2::xml_attr(xml2::xml_child(xml2::xml_children(xml2::xml_child(ws, "SampleList")), "DataSet"), "uri"))
  # names(k_return) <- utils::URLdecode(names(k_return))

  datasets <- xml2::xml_child(xml2::xml_children(xml2::xml_child(ws, "SampleList")), "DataSet")
  filenames <- utils::URLdecode(basename(xml2::xml_attr(datasets, "uri")))

  names(k_return) <- if (key_by == "sampleID") {
    ids <- xml2::xml_attr(datasets, "sampleID")
    if (anyNA(ids) || any(!nzchar(ids)) || anyDuplicated(ids)) {
      stop("Workspace sampleIDs must be present and unique.")
    }
    ids
  } else {
    filenames
  }


  if (!is.null(samples)) {
    k_return <- k_return[which(filenames %in% samples)]

    if (!length(k_return)) {
      if (verbose) {
        message("none of samples found.")
      }
      return(NULL)
    }
  }


  if (anyDuplicated(names(k_return)) != 0) {
    message("wsx_get_keywords: duplicate filenames. returning unique only.")
    k_return <- k_return[which(!duplicated(names(k_return)))]
  }

  k_return <- purrr::compact(k_return)

  if (!length(k_return)) {
    stop("No samples contain the requested keywords.")
  }

  if (length(return) == 2) {
    k_return <- purrr::list_flatten(k_return, name_spec = "{outer}")
    k_return <- list(vec = k_return[seq(1,length(k_return),2)],
                     df = k_return[seq(2,length(k_return),2)])
    k_return[["df2"]] <- tidyr::pivot_wider(
      dplyr::bind_rows(k_return[["df"]], .id = key_by)
    )
  }
  return(k_return)
}


