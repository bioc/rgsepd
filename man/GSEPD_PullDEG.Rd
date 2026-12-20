\name{GSEPD_PullDEG}
\alias{GSEPD_PullDEG}
%- Also NEED an '\alias' for EACH other topic documented here.
\title{Pull Differentially Expressed Genes}
\description{
After processing, if you want to easily access the differentially expressed transcript listing, this function will read in the default generated files, and apply filters as specified by the GSEPD master object (default p-values). It is internal since 1.47.4: the same vector is the filtered identifier list of a run's differential expression table, \code{resultTable(x, "de")} subset to adjusted p-values at or below the threshold.
}
\usage{
GSEPD_PullDEG(GSEPD, PTHRESH)
}
%- maybe also 'usage' for other objects documented here.
\arguments{
  \item{GSEPD}{the master list from \code{\link{GSEPD_INIT}}/\code{\link{GSEPD_Process}}, or a \code{\linkS4class{GSEPDResult}}}
  \item{PTHRESH}{
Specify the degree of stringency.}
}
\examples{
\dontshow{ # internal since 1.47.4; exercised through the test suite
  data(BodymapMicroResult)
  G <- GSEPD_ChangeOutput(resultConfig(BodymapMicroResult),
                          file.path(tempdir(), "GSEPD_Example"))
  stopifnot(is.character(rgsepd:::GSEPD_PullDEG(G, PTHRESH = 0.025)))
}
}
\value{
Returns a vector of ID#, suitable to row-subsetting of the finalCounts table.
}
\keyword{internal}

