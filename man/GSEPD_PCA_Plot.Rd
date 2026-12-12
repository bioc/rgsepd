\name{GSEPD_PCA_Plot}
\alias{GSEPD_PCA_Plot}
%- Also NEED an '\alias' for EACH other topic documented here.
\title{Principle Components Analysis figure generation}
\description{After processing the pipeline, users may want to have further PCA figures generated. This function takes a completed GSEPD object and generates informative figures, based on the differentially expressed genes.}
\usage{
GSEPD_PCA_Plot(GSEPD, customColors=FALSE)
}
%- maybe also 'usage' for other objects documented here.
\arguments{
  \item{GSEPD}{the master list from \code{\link{GSEPD_INIT}}/\code{\link{GSEPD_Process}}, or a \code{\linkS4class{GSEPDResult}}}
  \item{customColors}{
a boolean value, when FALSE, default behavior is to color points to match the test conditions. When TRUE, use sampleMeta$CustomColor column for a sample-by-sample user specification. This behavior disables the built-in legend. }
}
\value{ No return value. Given a config list, the two PDFs are written into the
run's output folder (the PCA of all genes, and of the differentially expressed
genes). Given a \code{\linkS4class{GSEPDResult}}, no device is opened and no file
is written: both figures land on the graphics device that is current when you
call it, one page each, so you choose the device, the size and the format.}


\examples{
  data(BodymapMicroResult)  # a small completed run: BodymapMicro, adipose vs blood
  G <- GSEPD_ChangeOutput(resultConfig(BodymapMicroResult),
                          file.path(tempdir(), "GSEPD_Example"))
  GSEPD_PCA_Plot(G)
  
}

\seealso{
GSEPD_PCA_Spec}
