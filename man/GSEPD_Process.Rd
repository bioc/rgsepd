\name{GSEPD_Process}
\alias{GSEPD_Process}
%- Also NEED an '\alias' for EACH other topic documented here.
\title{
Processing}
\description{Primary interface, use this function to kick off the pipeline.}
\usage{
GSEPD_Process(GSEPD, value = c("config", "result"))
}
%- maybe also 'usage' for other objects documented here.
\arguments{
  \item{value}{Which to return: \code{"config"} (default today) returns the master list exactly as before, now including the attached \code{result} object; \code{"result"} returns the \code{\linkS4class{GSEPDResult}} itself. The default will flip to \code{"result"} in a future release (deprecation schedule in the NEWS file).}
  \item{GSEPD}{
The initialized GSEPD master object to operate on.}
}
\details{
Runs the pipeline. If any files are already present matching the generated filenames, they will be reused. If you changed a parameter that would alter the generated filenames, new ones are created. If a customization parameter is not part of the filename (like a p-value cutoff), you should change the output folder to keep new files separate.}
\value{
Returns the GSEPD object post-processed, for use in further plotting functions. Optional.
}
\examples{
  data(BodymapMicro)
  data(BodymapMicroMeta)
  head(BodymapMicro[, 1:4])
  set.seed(42) # DESeq2 and goseq sampling is random; fix it for reproducibility
  G <- GSEPD_INIT(Output_Folder=file.path(tempdir(), "GSEPD_Example"),
                finalCounts=as.matrix(BodymapMicro),
                sampleMeta=BodymapMicroMeta,
                COLORS=c("green","black","red"))
  G <- GSEPD_ChangeConditions( G, c("adipose","blood")) #set testing groups first!   
  #G <- GSEPD_Process( G ) #would run DESeq2 and GOSeq and GSEPD comparing the two groups
 
  \donttest{ #the full pipeline takes about half a minute on this 300 gene fixture
  G <- GSEPD_Process( G )
  # the same run as one in-memory object (see GSEPDResult and GSEPD_Process's value=):
  # res <- GSEPD_Process(G, value = "result")
  # exportGSEPD(res, file.path(tempdir(), "GSEPD_Export"))
  }
 
}

\seealso{GSEPD_INIT}
