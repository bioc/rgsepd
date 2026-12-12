\name{GSEPD_Result}
\alias{GSEPD_Result}
\alias{GSEPD_ResultFiles}
\title{Collect a completed run into a GSEPDResult}
\usage{
GSEPD_Result(G)
GSEPD_ResultFiles(G, folder = G$Output_Folder)
}
\arguments{
  \item{G}{a GSEPD config list that has passed \code{\link{GSEPD_Process}}}
  \item{folder}{output folder to (re)derive file names from}
}
\value{
  \code{GSEPD_Result} returns an S4 \code{\linkS4class{GSEPDResult}};
  \code{GSEPD_ResultFiles} returns the named character vector of the
  canonical CSV paths of a run.
}
\description{
  Reads every CSV of a completed run back into one object. Errors unless
  conditions were set and a run completed. \code{GSEPD_Process(G,
  value = "result")} returns the same object, so only
  \code{GSEPD_Result} is exported; \code{GSEPD_ResultFiles} documents the
  canonical CSV inventory the exporter works from.
}
\seealso{\code{\link{GSEPDResult}}, \code{\link{GSEPD_Process}},
  \code{\link{exportGSEPD}}}

\examples{
G <- list(Conditions = c("a", "b"), C2T = c("ax2", "bx2"),
          Output_Folder = tempdir())
\dontrun{
GSEPD_ResultFiles(G)          # canonical inventory of run filenames
}
}
\keyword{internal}
