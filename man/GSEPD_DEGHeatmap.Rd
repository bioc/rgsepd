\name{GSEPD_DEGHeatmap}
\alias{GSEPD_DEGHeatmap}

\title{
 Differentially Expressed Genes Heatmap 
}
\description{
 Generates a gene-by-subject heatmap plot of differentially expressed genes.
 }
\usage{
 GSEPD_DEGHeatmap(G)
}
\arguments{
  \item{G}{the master list from \code{\link{GSEPD_INIT}}/\code{\link{GSEPD_Process}}, or a \code{\linkS4class{GSEPDResult}}}
}
\details{
 After GSEPD_Process() has created differential expression tables with known filenames, this function can read those tables and make heatmap plots for a subset of genes.  We use the N most significant genes, specified by the \code{MAX_Genes_for_Heatmap} parameter of the passed GSEPD object.
}
\value{
 This function doesn't return anything. Given a config list, four PDF files are created in the run's output folder: HM and HM- are all subjects from sampleMeta and finalCounts, HMS and HMS- are only those in the test groups. The hyphen indicates a smaller unlabeled figure. Given a \code{\linkS4class{GSEPDResult}}, only the primary HM figure is drawn, on the graphics device that is current when you call it: no device is opened and no file is written, and the smaller variants stay files that the pipeline writes. In each case the data is manipulated as in \code{GSEPD_Heatmap()} such that complete linkage clustering is performed on z-score normalized genes using the normalized counts directly from DESeq2::varianceStabilizingTransformation, which are displayed in the labeled figures. 
}
\examples{
  data(BodymapMicroResult)  # a small completed run: BodymapMicro, adipose vs blood
  G <- GSEPD_ChangeOutput(resultConfig(BodymapMicroResult),
                          file.path(tempdir(), "GSEPD_Example"))
  GSEPD_DEGHeatmap(G) # all parameters automatic
  
}
\keyword{ plot }
