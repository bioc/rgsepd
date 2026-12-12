\name{GSEPD_Projection_Plot}
\alias{GSEPD_Projection_Plot}
\title{Draw one gene set's projection figure on your own device}
\description{
  Draws the N-dimensional projection of one GO Term's genes: the axis between
  the two tested conditions as a black line with the group labels at its ends,
  each sample's closest point on the line, and the sample's projection distance
  as a dashed segment. This is the figure GSEPD writes as the multipage
  \code{OUT/SCGO/GSEPD.<C2T>.GO<number>.pdf}; here you choose the gene set, the
  page, and the graphics device - the package opens no device and writes no file.
}
\usage{
GSEPD_Projection_Plot(GSEPD, GO_Term, page = 1L)
}
\arguments{
  \item{GSEPD}{a \code{\linkS4class{GSEPDResult}} from a completed
    \code{\link{GSEPD_Process}} run, or the config list it came from}
  \item{GO_Term}{the category as it appears in the \code{merge} table, e.g.
    \code{"GO:0006915"}, taken with \code{resultTable(x, "merge")$category}}
  \item{page}{which pair of genes to display, counting from 1. A set of G genes
    has \code{G \%/\% 2} pages, the same numbering as the generated PDF.}
}
\value{
  the configuration list, invisibly. The figure is drawn on the current graphics
  device; nothing is written to disk.
}
\details{
  Requires the run's \code{merge} table: it is in a \code{GSEPDResult} object,
  and for a config list it is read from the run's CSV. Sets with fewer than two
  genes, and page numbers beyond the last pair, are errors. Per-geneset figures
  are drawn on request only: the pipeline writes them as files, and
  \code{\link{GSEPD_PCA_Spec}} draws a gene set's scatter figure on your device
  the same way.
}
\examples{
data(BodymapMicroResult)  # a small completed run: BodymapMicro, adipose vs blood
merge <- resultTable(BodymapMicroResult, "merge")
go <- merge$category[1]
table(merge$category)[go]   # genes in this set
\dontrun{
GSEPD_Projection_Plot(BodymapMicroResult, go)   # your device: call png(),
                                                # pdf() or use the pane first
GSEPD_Projection_Plot(BodymapMicroResult, go, page = 2L)
}
}
\seealso{\code{\link{ExtractProjection}}, \code{\link{GSEPD_PCA_Spec}},
  \code{\link{GSEPDResult}}}
\keyword{hplot}
