#' Obtain paths to populations/nodes/gates in a FlowJo workspace
#'
#' @param ws Path to a FlowJo workspace or a parsed XML document.
#' @param groups FlowJo groups to include; NULL includes all available groups.
#' @param collapse Whether to collect sample metadata into list columns.
#'
#' @return A data frame. With collapse = FALSE, sampleID and the decoded
#'   FilePath identify each sample. With collapse = TRUE, FileName, sampleID,
#'   and FilePath are parallel list columns. An empty selection returns a
#'   zero-row data frame with the corresponding columns.
#' @export
wsx_get_poppaths <- function(ws, groups = NULL, collapse = TRUE) {
  if (!is.logical(collapse) || length(collapse) != 1L || is.na(collapse)) {
    stop("collapse must be TRUE or FALSE.", call. = FALSE)
  }
  if (!is.null(groups) && (!is.character(groups) || anyNA(groups))) {
    stop("groups must be NULL or a character vector without missing values.",
         call. = FALSE)
  }

  ws_input <- ws
  ws <- check_ws(ws)
  ws_name <- xml2::xml_attr(ws, "nonAutoSaveFileName")
  if (is.na(ws_name) || !nzchar(ws_name)) {
    ws_name <- if (is.character(ws_input)) basename(ws_input) else NA_character_
  } else {
    ws_name <- basename(ws_name)
  }

  format_output <- function(rows) {
    rows$ws <- rep(ws_name, nrow(rows))
    if (collapse) {
      rows <- dplyr::summarise(rows,
                               FileName = list(FileName), sampleID = list(sampleID), FilePath = list(FilePath),
                               .by = c(PopulationFullPath, Population, ws))
    }
    rows <- as.data.frame(rows)
    rownames(rows) <- NULL
    rows
  }

  memberships <- wsx_get_groups(
    ws,
    collapse = NULL,
    filter_AllSamples = !("All Samples" %in% groups))

  ids <- if (is.null(groups)) {
    unique(memberships$sampleID)
  } else {
    unique(memberships$sampleID[memberships$FlowJoGroup %in% groups])
  }

  rel_nodes <- xml2::xml_find_all(ws, "./SampleList/Sample")
  datasets <- xml2::xml_child(rel_nodes, "DataSet")
  rel_nodes <- rel_nodes[xml2::xml_attr(datasets, "sampleID") %in% ids]

  if (length(rel_nodes) == 0L) {
    return(format_output(data.frame(
      FileName = character(),
      FilePath = character(),
      PopulationFullPath = character(),
      Population = character(),
      sampleID = character(),
      origin = character(),
      stringsAsFactors = FALSE
    )))
  }

  datasets <- xml2::xml_child(rel_nodes, "DataSet")
  sample_ids <- xml2::xml_attr(datasets, "sampleID")
  if (anyNA(sample_ids) || any(!nzchar(sample_ids)) || anyDuplicated(sample_ids)) {
    stop("Selected workspace samples must have unique, nonempty sampleIDs.",
         call. = FALSE)
  }
  uris <- xml2::xml_attr(datasets, "uri")
  if (anyNA(uris) || any(!nzchar(uris))) {
    stop("Selected workspace samples have missing dataset paths.", call. = FALSE)
  }
  file_paths <- utils::URLdecode(sub("^file:", "", uris))

  roots <- data.frame(
    FileName = basename(file_paths),
    FilePath = file_paths,
    PopulationFullPath = "root",
    Population = "root",
    sampleID = sample_ids,
    origin = "root",
    stringsAsFactors = FALSE
  )

  gg <- xml2::xml_find_all(rel_nodes, ".//Gate|.//Dependents")
  gates <- lapply(seq_along(gg), function(n) {
    parents <- xml2::xml_parents(gg[n])
    sample_node <- parents[xml2::xml_name(parents) == "Sample"]
    sample_id <- xml2::xml_attr(xml2::xml_child(sample_node, "DataSet"), "sampleID")
    file_path <- file_paths[match(sample_id, sample_ids)]
    populations <- parents[xml2::xml_name(parents) %in%
                             c("AndNode", "OrNode", "NotNode", "Population")]
    full_path <- paste(rev(xml2::xml_attr(populations, "name")), collapse = "/")

    data.frame(
      FileName = basename(file_path),
      FilePath = file_path,
      PopulationFullPath = full_path,
      Population = basename(full_path),
      sampleID = sample_id,
      origin = xml2::xml_name(gg[n]),
      stringsAsFactors = FALSE
    )
  })

  gates_df <- dplyr::bind_rows(roots, dplyr::bind_rows(gates))
  gates_list <- split(gates_df, gates_df$sampleID)
  gates_list <- lapply(gates_list, function(rows) {
    duplicate_path <- duplicated(rows$PopulationFullPath) |
      duplicated(rows$PopulationFullPath, fromLast = TRUE)
    rows <- rows[!(duplicate_path & rows$origin == "Dependents"), , drop = FALSE]
    if (anyDuplicated(rows$PopulationFullPath)) {
      stop("PopulationFullPaths are not unique for sampleID ", rows$sampleID[1],
           ". Check the workspace gating tree.", call. = FALSE)
    }
    rows
  })

  # Reuse short names for samples with identical gating trees.
  trees <- unique(lapply(gates_list, function(rows) rows$PopulationFullPath))
  short_paths <- lapply(trees, shortest_unique_path)
  gates_list <- lapply(gates_list, function(rows) {
    tree_index <- which(vapply(trees, function(paths) {
      identical(paths, rows$PopulationFullPath)
    }, logical(1)))
    rows$Population <- unname(short_paths[[tree_index]])
    rows
  })

  gates_out <- dplyr::bind_rows(gates_list)
  gates_out <- gates_out[
    order(gates_out$FileName, gates_out$FilePath, gates_out$sampleID),
    , drop = FALSE
  ]
  format_output(gates_out)
}


# wsx_get_poppaths <- function(ws,
#                              groups = NULL,
#                              collapse = T) {
#
#   ws <- check_ws(ws)
#
#   ids <- wsx_get_groups(ws, collapse = NULL)
#
#   if (is.null(groups)) {
#     groups <- unique(ids[,"FlowJoGroup", drop=T])
#   }
#   ids <- ids[which(ids$FlowJoGroup %in% groups),"sampleID"]
#   rel_nodes <- xml2::xml_children(xml2::xml_child(ws, "SampleList"))
#   rel_nodes <- rel_nodes[which(sapply(seq_along(rel_nodes),
#                                       function(x) xml2::xml_attrs(xml2::xml_child(rel_nodes[[x]], "DataSet"))[["sampleID"]]) %in% ids)]
#   gg <- xml2::xml_find_all(rel_nodes, ".//Gate|.//Dependents")
#
#   gates <- lapply(seq_along(gg), function(n) {
#
#     prnts <- xml2::xml_parents(gg[n])
#
#     s_node <- prnts[which(xml2::xml_name(prnts) == "Sample")]
#     sampleID <- xml2::xml_attr(xml2::xml_child(s_node, "DataSet")[[1]], "sampleID")
#     FilePath <- gsub("^file:", "", xml2::xml_attr(xml2::xml_child(s_node, "DataSet")[[1]], "uri"))
#     FileName <- basename(FilePath)
#
#     p_nodes <- prnts[which(xml2::xml_name(prnts) %in% c("AndNode", "OrNode", "NotNode", "Population"))]
#     PopulationFullPath <- paste(rev(xml2::xml_attr(p_nodes, "name")), collapse = "/")
#     Population <- basename(PopulationFullPath)
#
#     if (xml2::xml_name(gg[n]) == "Dependents") {
#       origin <- "Dependents"
#     } else {
#       origin <- "Gate"
#     }
#
#
#     return(data.frame(FileName = FileName,
#                       PopulationFullPath = PopulationFullPath,
#                       Population = Population,
#                       sampleID = sampleID,
#                       origin = origin,
#                       stringsAsFactors = F))
#   })
#
#   roots <- do.call(rbind, lapply(rel_nodes, function(y) {
#     data.frame(FileName = basename(xml2::xml_attr(xml2::xml_child(y, "DataSet"), "uri")),
#                PopulationFullPath = "root",
#                Population = "root",
#                sampleID = xml2::xml_attr(xml2::xml_child(y, "DataSet"), "sampleID"),
#                origin = "root",
#                stringsAsFactors = F)
#   }))
#
#   gates_df <- do.call(rbind, gates)
#   gates_df <- rbind(roots,gates_df)
#   gates_list <- split(gates_df, gates_df$sampleID)
#   # remove duplicate rows from gate+dependents
#   gates_list <- lapply(gates_list, function(y) {
#     ex <- base::intersect(c(which(duplicated(y$PopulationFullPath)),
#                             which(duplicated(y$PopulationFullPath, fromLast=T))),
#                           which(y$origin == "Dependents"))
#     if (length(ex) > 0) {
#       y <- y[-ex,]
#     }
#     return(y)
#   })
#
#   full_paths <- unique(lapply(gates_list, function(y) {
#     if (length(unique(y$PopulationFullPath)) != length(y$PopulationFullPath)) {
#       stop("PopulationFullPaths not unique which cannot or should not be. Check.")
#     }
#     y$PopulationFullPath
#   }))
#   auto_paths <- lapply(full_paths, function(y) shortest_unique_path(y))
#
#   for (y in seq_along(gates_list)) {
#     gates_list[[y]][["Population"]] <- auto_paths[[which(sapply(full_paths, function(z) identical(z,  gates_list[[y]][["PopulationFullPath"]])))]]
#   }
#   gates_out <- do.call(rbind, gates_list)
#   gates_out <- gates_out[order(gates_out$FileName),]
#   rownames(gates_out) = seq(1,nrow(gates_out),1)
#   gates_out[,"ws"] <- basename(xml2::xml_attr(ws, "nonAutoSaveFileName"))
#   gates_out <- gates_out[,-which(names(gates_out) == "sampleID")]
#
#   if (collapse) {
#     gates_out <-
#       gates_out |>
#       dplyr::group_by(PopulationFullPath, Population, ws) |>
#       dplyr::summarise(FileName = list(FileName), .groups = "drop")
#   }
#
#   return(as.data.frame(gates_out))
# }
