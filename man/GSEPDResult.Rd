\name{GSEPDResult}
\alias{GSEPDResult}
\alias{GSEPDResult-class}
\alias{show,GSEPDResult-method}
\title{In-memory result of a completed GSEPD run}
\description{
  An S4 container collecting the full table set of a finished
  \code{\link{GSEPD_Process}} run into one object, with its config and
  the package versions in effect when it was collected. Create it with
  \code{\link{GSEPD_Result}}, persist it with \code{\link{saveGSEPD}},
  and re-emit its files with \code{\link{exportGSEPD}}.
}
\section{Slots}{
  \describe{
    \item{\code{config}}{the GSEPD list produced by \code{\link{GSEPD_INIT}}}
    \item{\code{tables}}{named list of data.frames: counts, de, annote,
      annote_filter, go, go_up, go_down, go2, merge, hma, alpha, beta, seg, hmg1, hmg2}
    \item{\code{created}}{POSIXct time of collection}
    \item{\code{versions}}{named character list of package versions}
  }
}
\value{
An S4 object; construct it with \code{\link{GSEPD_Result}} from a
completed run, or directly via \code{new("GSEPDResult", ...)}.
}
\examples{
# small offline stand-in (a real run produces many more tables):
res <- new("GSEPDResult",
           config   = list(Conditions = c("a", "b"), C2T = c("ax2", "bx2"),
                           Output_Folder = tempdir()),
           tables   = list(de = data.frame(id = "NM_1", log2FoldChange = 1,
                                           pval = 0.01, padj = 0.05)),
           created  = Sys.time(),
           versions = list(rgsepd = "1.47.0"))
resultTables(res)
resultTable(res, "de")
}

\seealso{\code{\link{GSEPD_Result}}, \code{\link{resultTables}}}
