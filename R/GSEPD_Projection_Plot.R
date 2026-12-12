###
## user-plot mode: one gene set's projection figure, on the caller's device.
## GSEPD_ProjectionProcessor() writes the multipage SCGO/GSEPD.*.pdf files for
## every significant set; this draws one set, one page, and opens no device.
GSEPD_Projection_Plot <- function(GSEPD, GO_Term, page = 1L) {
  M.data <- if (is(GSEPD, "GSEPDResult")) GSEPD@tables$merge else NULL # in the object?
  GSEPD <- .as_config(GSEPD)   # 2c: accepts GSEPDResult too

  if (is.null(GSEPD$Conditions))
    stop("Must specify conditions to test with GSEPD_ChangeConditions before GSEPD_Projection_Plot")
  if (is.null(M.data)) {
    if (!hasGSEPD(GSEPD, "merge", GSEPD_MFile(GSEPD)))
      stop("Cannot draw the projection figure because the .MERGE table is not found,",
           " be sure to run a full GSEPD_Process() first")
    M.data <- readGSEPD(GSEPD, "merge", GSEPD_MFile(GSEPD),
                        as.is = TRUE, header = TRUE, row.names = 1)
  }
  txIDs <- unique(M.data$REFSEQ[M.data$category == GO_Term])
  if (length(txIDs) < 2)
    stop(sprintf("GSEPD_Projection_Plot: gene set '%s' has %d gene(s); pages need at least 2",
                 GO_Term, length(txIDs)))

  nPages <- length(txIDs) %/% 2
  if (page < 1L || page > nPages)
    stop(sprintf("GSEPD_Projection_Plot: '%s' has %d pages, pair %d is genes %d-%d; asked for page %d",
                 GO_Term, nPages, page, 2 * page - 1, 2 * page, page))

  ExtractProjection(GSEPD, txids = txIDs, DRAWING = TRUE,
                    GN = c(2 * page - 1L, 2 * page),
                    PRINTING = FALSE,
                    plotTitle = M.data$Term.x[M.data$category == GO_Term][1])
  invisible(GSEPD)
}
