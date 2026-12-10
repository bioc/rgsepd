\name{BodymapMicroResult}
\alias{BodymapMicroResult}
\docType{data}
\title{
A completed small GSEPD run, for examples
}
\description{
  A \code{\linkS4class{GSEPDResult}} from a full \code{\link{GSEPD_Process}} run on \code{\link{BodymapMicro}} (adipose against blood). Package examples pass it to the display functions so they demonstrate real results in milliseconds, without running the pipeline and without writing into your working directory.
}
\usage{data(BodymapMicroResult)}
\format{
  A \code{\linkS4class{GSEPDResult}} object: the run's configuration list, plus 15 full precision tables (\code{de}, \code{go}, \code{merge}, \code{alpha}, \code{beta}, \code{seg}, and the rest of \code{\link{GSEPD_ResultFiles}}).
}
\details{
  Built on the package test fixture with seed 42 under rgsepd 1.47.0 / DESeq2 1.54.1; the pipeline is stochastic (DESeq2 dispersion, goseq sampling), so a fresh run on the same data is reproducible only with the same seed and versions.

  The stored configuration carries the relative output paths it was built with. Point it at a folder you own before calling anything that draws figures: \code{GSEPD_ChangeOutput(resultConfig(BodymapMicroResult), file.path(tempdir(), "GSEPD_Example"))}.
}
\value{
 A \code{\linkS4class{GSEPDResult}}; read its tables with \code{\link{resultTables}}, \code{\link{resultTable}}, \code{\link{deTable}} and \code{\link{projections}}.
}
\examples{
data(BodymapMicroResult)
show(BodymapMicroResult)
resultTables(BodymapMicroResult)
head(deTable(BodymapMicroResult))
}
\keyword{datasets}
