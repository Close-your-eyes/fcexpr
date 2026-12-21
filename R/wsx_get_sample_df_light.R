#' Get information on samples in a flowjo workspace
#'
#' Info on group belonging, some keywords which form the identity of FCS files
#' and location on disk as stored in the ws. Th summary is a collapsed version
#' which can be used to check whether there are sample in one FlowJoGroup that
#' have the same $FIL keyword(=name). Because CytoML::flowjo_to_gatingset may
#' complain that one of these files does not match, if either one is to be
#' imported. In comparison to wsx_get_sample_df, local FCS file existence (as on
#' disk on the current machine is not checked); also no sample selection takes
#' place here.
#'
#' @param ws path to a flowjo workspace
#'
#' @return list of data frames
#' @export
#'
#' @examples
wsx_get_sample_df_light <- function(ws) {

  fcskeywords <- c("$DATE", "$FIL", "$TOT", "$ETIM", "$BTIM")
  paths <- wsx_get_fcs_paths(ws, split = F, filter_AllSamples = T)
  paths$sampleID <- as.character(paths$sampleID)

  kwlist <- wsx_get_keywords(
    ws,
    return = c("data.frame", "vector"),
    keywords = fcskeywords,
    key_by = "sampleID"
  )

  # Report missing metadata instead of silently omitting workspace samples.
  kwl <- kwlist[["vec"]]
  complete_keywords <- vapply(paths$sampleID, function(sample_id) {
    sample_keywords <- kwl[[sample_id]]
    all(fcskeywords %in% names(sample_keywords)) && all(!is.na(sample_keywords[fcskeywords]) & nzchar(trimws(sample_keywords[fcskeywords])))
  }, logical(1))


  if (any(!complete_keywords)) {
    affected <- unique(paste0(paths$FileName[!complete_keywords], " (sampleID ", paths$sampleID[!complete_keywords], ")"))
    stop("Missing or empty FCS identity keywords for workspace samples: ", paste(affected, collapse = ", "), ". Check their workspace keywords.", call. = FALSE)
  }

  fcs_ident <- tibble::enframe(
    fcexpr:::get_fcs_identities(
      kwl = kwl[unique(paths$sampleID)],
      allow_duplicates = TRUE
    ),
    name = "sampleID",
    value = "identity")

  keys <- dplyr::left_join(kwlist[["df2"]], fcs_ident, by = "sampleID")

  sampledf <- paths |>
    dplyr::left_join(keys, by = "sampleID") |>
    dplyr::mutate(sampleID = as.numeric(sampleID)) |>
    dplyr::mutate(FileFolder = basename(dirname(FilePath)), .after = FilePath) |>
    dplyr::arrange(sampleID) |>
    dplyr::rename("FlowJoFilePath" = FilePath, "FlowJoFileName" = FileName, "FlowJoFileFolder" = FileFolder)

  fil_summary <- sampledf |>
    tidyr::nest(.key = "sample_info", .by = c(FlowJoGroup, `$FIL`)) |>
    dplyr::rowwise() |>
    dplyr::mutate(FileNames = paste(sample_info$FlowJoFileName, collapse = ", ")) |>
    dplyr::mutate(n_samples = nrow(sample_info)) |>
    dplyr::mutate(n_TOT = length(unique(sample_info$`$TOT`))) |>
    dplyr::mutate(n_folders = length(unique(dirname(sample_info$FlowJoFilePath)))) |>
    dplyr::ungroup()

  return(list(sampledf = sampledf, summary = fil_summary))
}
