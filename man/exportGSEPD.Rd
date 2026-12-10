\name{exportGSEPD}
\alias{exportGSEPD}
\title{Re-emit the CSV table set from a GSEPDResult}
\usage{
exportGSEPD(result, dir)
}
\arguments{
  \item{result}{a \code{\linkS4class{GSEPDResult}}}
  \item{dir}{target folder, created if absent; chosen explicitly by the user}
}
\value{the named character vector of written paths, invisibly}
\description{
  Writes the fifteen result tables as the same CSV files the pipeline
  produces. Plots are not part of this: call the plot functions or open
  a graphics device yourself. This is the explicit counterpart to the
  implicit \code{OUT/} behavior, which is on a deprecation path.
}
\seealso{\code{\link{GSEPD_Result}}, \code{\link{saveGSEPD}}}

\examples{
res <- new("GSEPDResult", config = list(C2T = c("ax2","bx2"),
                                        Conditions = c("a","b")),
           tables = list(de = data.frame(id = "NM_1", padj = 0.05)),
           created = Sys.time(), versions = list(rgsepd = "1.47.0"))
exportGSEPD(res, file.path(tempdir(), "run-out"))
}
