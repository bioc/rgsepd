\name{GSEPD_PCA_Spec}
\alias{GSEPD_PCA_Spec}
%- Also NEED an '\alias' for EACH other topic documented here.
\title{Specialized PCA Plot}
\description{After processing the pipeline, users may want to have further PCA figures generated. This function takes a completed GSEPD object and generates informative figures. This function includes parameters to specify a particular GO-Term of interest.}
\usage{
GSEPD_PCA_Spec(GSEPD, GOT, MDATA = NULL, customColors=FALSE)
}
%- maybe also 'usage' for other objects documented here.
\arguments{
  \item{GSEPD}{the master list from \code{\link{GSEPD_INIT}}/\code{\link{GSEPD_Process}}, or a \code{\linkS4class{GSEPDResult}}}
  \item{GOT}{
The GO-Term you'd like to specifically analyse. It should be found in the .MERGE file.}
  \item{MDATA}{
Optionally, pass in the .MERGE dataset, if missing, we'll try to read the already-processed file from the output directory. This option exists because reading that file repeatedly is quite slow, so you're recommended to read it in once in advance if you intend on making more than a couple GO-Term specific plots.}
  \item{customColors}{
a boolean value, when FALSE, default behavior is to color points to match the test conditions. When TRUE, use sampleMeta$CustomColor column for a sample-by-sample user specification. This behavior disables the built-in legend. }
}
\value{ No return value. The figure is drawn on the graphics device that is
current when you call it: no device is opened and no file is written, so call
\code{png()}, \code{pdf()} or use the graphics pane first.}
\note{
This function uses either princomp() or prcomp() as necessary, depending on sample count vs gene count.}
\examples{
  data(BodymapMicroResult)  # a small completed run: BodymapMicro, adipose vs blood
  G <- GSEPD_ChangeOutput(resultConfig(BodymapMicroResult),
                          file.path(tempdir(), "GSEPD_Example"))
  MDATA <- resultTable(BodymapMicroResult, "merge")  # the MERGE table of the run
  GOT <- MDATA$category[1]  # choose a GO term that is definitely in the output data
  
  GSEPD_PCA_Spec(G, GOT, MDATA=MDATA) 
}
\seealso{
GSEPD_PCA_Plot}

